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
