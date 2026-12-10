"""Opt-in exact polygonal body-force partitions without extra BIE unknowns.

Pressure must be continuous inside each mechanical region. Discontinuous
pressure traces must remain explicit mechanical interfaces. Straight 2D
polygons only; no thin-zone deletion or pressure extrapolation is performed.
"""
from dataclasses import replace
import numpy as np
from .meshes import Mesh


def prepare(region):
    specs=region['spec'].get('body_patches')
    if specs is None:return
    from shapely.geometry import LineString,Point,Polygon
    from shapely.geometry.polygon import orient
    from shapely.ops import polygonize,unary_union
    from shapely import get_coordinates
    mesh=region['mesh']
    if region['mat'].gamma!=0 or 'pore_pressure_affine' in region['spec']['material']:
        raise ValueError('Body patches replace the body and pressure fields; omit a competing constant field.')
    if mesh.dimension!=2 or mesh.order!=2 or not specs:
        raise ValueError('Body patches require straight quadratic 2D regions.')
    if not np.allclose(mesh.curves[:,1],(mesh.curves[:,0]+mesh.curves[:,2])/2,atol=1e-10,rtol=0):
        raise ValueError('Curved body-patch boundaries are unsupported.')
    domains=list(polygonize(unary_union([LineString(c[[0,2]]) for c in mesh.curves])))
    if len(domains)!=1:raise ValueError('Body patches require one simple polygonal region.')
    domain=domains[0]; patches=[]
    tolerance=1e-9*max(1,domain.area)
    for spec in specs:
        polygon=Polygon(spec['polygon'])
        coeff=np.asarray(spec['pressure'],float);gamma=spec['gamma_total']
        if (not polygon.is_valid or polygon.is_empty or polygon.interiors or polygon.area<=0 or
            coeff.shape!=(3,) or not np.isfinite(coeff).all() or not np.isfinite(gamma) or gamma<0):
            raise ValueError('Valid body polygon, affine pressure and total unit weight required.')
        polygon=orient(polygon,sign=1)
        if polygon.difference(domain).area>tolerance:raise ValueError('Body patch outside mechanical region.')
        xy=np.asarray(polygon.exterior.coords[:-1])
        if np.min(coeff[0]+xy@coeff[1:])<-1e-6:raise ValueError('Negative body-patch pressure.')
        for other in patches:
            if polygon.intersection(other['polygon']).area>tolerance:raise ValueError('Overlapping body patches.')
            common=polygon.boundary.intersection(other['polygon'].boundary)
            if common.length>1e-9:
                points=get_coordinates(common)
                delta=coeff-other['pressure']
                if np.max(abs(delta[0]+points@delta[1:]))>1e-6:
                    raise ValueError('Discontinuous pressure requires an explicit mechanical interface.')
        # One straight quadratic source panel per polygon edge. Adaptive
        # quadrature resolves proximity; these panels add no elastic unknowns.
        vertices=[];elements=[]
        for a,b in zip(xy,np.roll(xy,-1,axis=0)):
            start=len(vertices);vertices.extend([a,(a+b)/2]);elements.append([start,start+1,(start+2)%(2*len(xy))])
        source=Mesh(vertices,elements,2,2)
        force=np.array([0.,-gamma])-coeff[1:]
        mat=replace(region['mat'],gamma=float(np.linalg.norm(force)),gravity_direction=tuple(force) if np.any(force) else (0.,-1.))
        patches.append(dict(polygon=polygon,mesh=source,mat=mat,pressure=coeff,gamma_total=gamma))
    union=unary_union([p['polygon'] for p in patches])
    if domain.symmetric_difference(union).area>tolerance:raise ValueError('Body patches do not tile the mechanical region.')
    pressure=[]
    for x in mesh.x:
        candidates=[p for p in patches if p['polygon'].distance(Point(x))<1e-7]
        if not candidates:raise ValueError('No body patch covers boundary field point.')
        values=[p['pressure'][0]+x@p['pressure'][1:] for p in candidates]
        if max(values)-min(values)>1e-5:raise ValueError('Ambiguous boundary pressure trace.')
        pressure.append(max(0.,float(np.mean(values))))
    region['body_patches']=patches
    region['body_patch_domain']=domain
    region['patch_pressure']=np.array(pressure)
    mesh.requires_body_patch_sources=True


def resultant(region,origin=None):
    """Exact force and moment of the effective body field, about origin."""
    if 'body_patches' not in region:return None
    origin=np.zeros(2) if origin is None else np.asarray(origin)
    value=np.zeros(3)
    for p in region['body_patches']:
        force=p['polygon'].area*p['mat'].body_force
        x=np.array(p['polygon'].centroid.coords[0])-origin
        value+=np.r_[force,x[0]*force[1]-x[1]*force[0]]
    return value


def boundary_rhs(region):
    from .slip_surface_dd.fmm_contact import DisplacementGravityFMM
    value=np.zeros_like(region['mesh'].x);reports=[]
    for p in region['body_patches']:
        op=DisplacementGravityFMM(p['mesh'],p['mat'],region['mesh'].x,p=8,theta=.35,leaf=4,max_points=200_000_000)
        u,_=op.evaluate();value+=u;reports.append(op.report)
    return value,dict(active=True,integration='polygonal body partitions; no extra elastic unknowns',patches=reports)


def _patch_sources(patch, points, policy):
    """Known volume-force displacement/stress, also outside this one patch.

    The closed-polygon identity is the same as gravity.integrand; this is
    an independent direct quadrature path, not the boundary FMM. A target
    on a straight source face has an identically zero r.n contribution.
    """
    from .gravity import integrand
    mesh = patch['mesh'].recentered()
    mat = patch['mat']
    points = np.asarray(points, dtype=float)
    origin = patch['mesh'].vertices[0]
    displacement = np.zeros((len(points), 2))
    stress = np.zeros((len(points), 3, 3))
    reports = []
    for index, world in enumerate(points):
        x = world-origin
        total = np.zeros(11)
        errors = np.zeros(11)
        details = []
        for e in range(mesh.ne):
            normal = mesh.normal[e*mesh.nfield]
            distance_to_line = np.max(abs((mesh.curves[e]-x)@normal))
            if distance_to_line <= 64*np.finfo(float).eps*max(1., mesh.scale, np.linalg.norm(x)):
                details.append(dict(element=e, converged=True, method='flat_collinear_zero', evaluations=0))
                continue
            _, distance = mesh.closest(e, x)
            first = 'de' if distance/mesh.element_length[e] < policy.near_ratio else 'gauss'
            count = 0
            converged = False
            target = np.r_[np.full(2, policy.displacement_tol), np.full(9, policy.stress_tol)]/mesh.ne
            for method in ([first, 'de'] if first == 'gauss' else [first]):
                previous = None
                consecutive = 0
                for level in range(min(6, policy.max_de_level if method == 'de' else policy.max_gauss_level)+1):
                    order = [8, 12, 20, 32, 48, 72, 112][level]
                    s, w = mesh.integration_rule(e, x, method=method, level=level, order=order)
                    count += len(w)
                    if count > policy.max_points:
                        raise RuntimeError('Body-patch interior quadrature point budget exceeded.')
                    y, jacobian, normals = mesh.geometry(e, s)
                    u, gradient = integrand(x, y, normals, mat, gradient=True)
                    sigma = mat.stress((gradient+gradient.transpose(0, 2, 1))/2)
                    values = np.c_[u, sigma.reshape(-1, 9)]
                    weights = w*jacobian
                    value = weights@values
                    floor = 64*np.finfo(float).eps*(abs(weights)@abs(values))
                    if not np.isfinite(value).all():
                        raise RuntimeError('Nonfinite body-patch interior quadrature.')
                    if previous is not None:
                        error = np.maximum(abs(value-previous), floor)
                        consecutive = consecutive+1 if np.all(error <= target) else 0
                        if consecutive >= 2:
                            converged = True
                            break
                    previous = value.copy()
                if converged:
                    break
            if not converged:
                raise RuntimeError('Body-patch interior quadrature tolerance unmet.')
            total += value
            errors += error
            details.append(dict(element=e, converged=True, method=method, evaluations=count))
        displacement[index] = total[:2]
        stress[index] = total[2:].reshape(3, 3)
        reports.append(dict(converged=True, point=world.tolist(), error_estimate=errors.tolist(), elements=details))
    return displacement, stress, reports


def interior_sources(region, points, policy=None):
    """Explicit known-force contribution only; not the complete interior field.

    Existing unsupported bulk/interior entry points remain guarded. Callers
    must add their certified boundary and plastic-source contributions.
    """
    from .precision import QuadraturePolicy
    from shapely.geometry import Point
    if 'body_patches' not in region:
        raise ValueError('A prepared body-patch region is required.')
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 2 or not np.isfinite(points).all():
        raise ValueError('Finite 2D interior points required.')
    if any(not any(p['polygon'].covers(Point(x)) for p in region['body_patches']) for x in points):
        raise ValueError('Body-patch target outside the host region.')
    policy = policy or QuadraturePolicy()
    local_policy = replace(policy, displacement_tol=policy.displacement_tol/len(region['body_patches']),
                          stress_tol=policy.stress_tol/len(region['body_patches']))
    u = np.zeros((len(points), 2))
    stress = np.zeros((len(points), 3, 3))
    reports = []
    for patch in region['body_patches']:
        pu, ps, detail = _patch_sources(patch, points, local_policy)
        u += pu
        stress += ps
        reports.append(detail)
    return u, stress, dict(converged=True, contribution='known body force only', patches=reports)


def interior_fields(region, points, displacement, effective_traction, policy=None, *, factor=1.):
    """Explicit complete field for prescribed patches and supplied BIE fields.

    Tractions must include the prescribed pressure offset, as returned by
    BoundaryActions/ClosedInterface. This does not solve bulk plasticity or
    certify the boundary discretization. Generic unsupported paths stay closed.
    """
    import copy
    from .precision import fields, QuadraturePolicy
    if isinstance(factor, bool) or not isinstance(factor, (int, float, np.number)) or not np.isfinite(factor) or factor < 0:
        raise ValueError('Finite nonnegative known-body load factor required.')
    if 'body_patches' not in region or region['mat'].gamma != 0:
        raise ValueError('A prepared body-patch region with no competing constant force is required.')
    from shapely.geometry import Point
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 2 or not np.isfinite(points).all():
        raise ValueError('Finite 2D interior points required.')
    if any(not region['body_patch_domain'].contains(Point(x)) for x in points):
        raise ValueError('Complete body-patch field points must be strictly inside the host.')
    policy = policy or QuadraturePolicy()
    mesh = copy.copy(region['mesh'])
    mesh.requires_body_patch_sources = False
    boundary_policy = replace(policy, displacement_tol=policy.displacement_tol/2,
                              stress_tol=policy.stress_tol/2)
    source_policy = replace(boundary_policy,
                            displacement_tol=boundary_policy.displacement_tol/max(1., factor),
                            stress_tol=boundary_policy.stress_tol/max(1., factor))
    u, stress, reports = fields(points, mesh, region['mat'], displacement, effective_traction, boundary_policy)
    bu, bs, known = interior_sources(region, points, source_policy)
    u += factor*bu
    stress += factor*bs
    target = np.r_[np.full(2, policy.displacement_tol), np.full(5, policy.stress_tol)]
    for index, report in enumerate(reports):
        body_error = sum((np.asarray(p[index]['error_estimate']) for p in known['patches']), start=np.zeros(11))
        error = np.asarray(report['error_estimate'])+factor*body_error[[0, 1, 2, 3, 5, 6, 10]]
        report.update(error_estimate=error.tolist(), tolerance=target.tolist(),
                      converged=bool(report['converged'] and np.all(error <= target)),
                      prescribed_body_factor=float(factor), stress_convention='effective',
                      body_partition_quadrature=[p[index] for p in known['patches']])
        if not report['converged']:
            report['error_code'] = 'QUADRATURE_TOLERANCE_UNMET'
    return u, stress, reports
