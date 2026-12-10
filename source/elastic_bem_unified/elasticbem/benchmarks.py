"""P8 reproducible finite-domain fixtures and independent cylinder references.

These are explicit benchmark inputs, not automatic application defaults.
Quarter-cylinder symmetry gives a single nonconvex closed loop; no multiply
connected mesh/half-space kernel or assumed stable F=1 slope is introduced.
"""
import copy
from numbers import Real
import numpy as np
from scipy.optimize import brentq
from .adaptive_geometry import triangulate_polygon,_clip,cross,area,_valid_polygon
from .plastic_support import SupportCell


def polygon_boundary(polygon,edge_bcs,max_length,grading=1.):
    polygon=_valid_polygon(polygon)
    if not np.isfinite([max_length,grading]).all() or max_length<=0 or grading<1 or len(edge_bcs)!=len(polygon):raise ValueError('Matching edge BCs, positive boundary size and grading>=1 required.')
    for bc in edge_bcs:
        if list(bc.get('type',[])) not in (['u','u'],['u','t'],['t','u'],['t','t']) or np.asarray(bc.get('values',[])).shape!=(2,) or not np.isfinite(np.asarray(bc['values'],float)).all():
            raise ValueError('Benchmark boundaries require two finite constant per-edge BC values and u/t component types.')
    vertices=[];elements=[];bcs=[]
    # Each geometric edge owns independent quadratic midpoints; loop endpoints
    # are shared, while discontinuous field values remain element-specific.
    starts=[];cuts=[]
    for a,b in zip(polygon,np.roll(polygon,-1,axis=0)):
        n=max(1,int(np.ceil(grading*np.linalg.norm(b-a)/max_length)));s=np.linspace(0,1,n+1)
        t=s if grading==1 else s**grading/(s**grading+(1-s)**grading)
        cuts.append(n);starts.extend(a+(b-a)*v for v in t[:-1])
    # Walk again to retain the input corner's exact BC identity at each cut.
    vertices=[np.asarray(v).tolist() for v in starts];cursor=0;count=len(starts)
    for edge,(a,b) in enumerate(zip(polygon,np.roll(polygon,-1,axis=0))):
        n=cuts[edge]
        for j in range(n):
            left=cursor;right=(cursor+1)%count
            mid=(np.array(vertices[left])+vertices[right])/2;index=len(vertices);vertices.append(mid.tolist())
            elements.append([left,index,right]);bc=copy.deepcopy(edge_bcs[edge]);bc['elements']=[len(elements)-1];bcs.append(bc);cursor+=1
    return vertices,elements,bcs


def _clean_convex(polygon,tol):
    points=[]
    for p in polygon:
        if not points or np.linalg.norm(p-points[-1])>tol:points.append(p)
    if len(points)>1 and np.linalg.norm(points[0]-points[-1])<=tol:points.pop()
    changed=True
    while changed and len(points)>3:
        changed=False
        for i in range(len(points)):
            a,b,c=points[i-1],points[i],points[(i+1)%len(points)]
            if abs(cross(b-a,c-b))<=tol*max(np.linalg.norm(b-a),np.linalg.norm(c-b)):
                points.pop(i);changed=True;break
    return np.array(points)


def polygon_grid_supports(polygon,size):
    """Exact clipping of convex host ears by rectangular grid cells.

    Unlike unconstrained Delaunay centroid filtering, this retains concave
    boundary segments and cannot silently leave crossed triangles or gaps.
    """
    polygon=np.asarray(polygon,float)
    if not np.isfinite(size) or size<=0:raise ValueError('Positive support-grid size required.')
    triangles=triangulate_polygon(polygon);lo=polygon.min(axis=0);hi=polygon.max(axis=0);cells=[]
    counts=np.maximum(1,np.ceil((hi-lo)/size).astype(int));tol=1e-12*max(hi-lo)
    for i in range(counts[0]):
        for j in range(counts[1]):
            a=lo+(hi-lo)*np.array([i,j])/counts;b=lo+(hi-lo)*np.array([i+1,j+1])/counts
            rectangle=np.array([[a[0],a[1]],[b[0],a[1]],[b[0],b[1]],[a[0],b[1]]])
            for triangle in triangles:
                clipped=_clip(rectangle,triangle)
                if len(clipped)<3 or abs(area(clipped))<tol**2:continue
                p=_clean_convex(clipped,tol)
                if len(p)<3 or abs(area(p))<tol**2:continue
                if area(p)<0:p=p[::-1]
                pieces=[p] if len(p)<=4 else [p[[0,k,k+1]] for k in range(1,len(p)-1)]
                for piece in pieces:
                    cell=SupportCell(piece);cells.append(dict(vertices=cell.vertices.tolist(),id=f'grid:{len(cells)}'))
    return cells


def cylinder_model(angular=8,radial=2,*,inner=1.,outer=2.,pressure=10.,E=30000.,nu=.3,cohesion=10.,plastic=True,boundary_h=None,boundary_grading=1.,radial_grading=1.,inner_band_rings=None):
    if not isinstance(angular,int) or isinstance(angular,bool) or angular<2 or not isinstance(radial,int) or isinstance(radial,bool) or radial<1:
        raise ValueError('Cylinder angular>=2 and radial>=1 required.')
    if not np.isfinite([inner,outer,pressure,E,nu,cohesion]).all() or not 0<inner<outer or pressure<0:raise ValueError('Invalid finite cylinder geometry/load.')
    angles=np.linspace(0,np.pi/2,angular+1);directions=np.c_[np.cos(angles),np.sin(angles)]
    directions[0]=[1.,0.];directions[-1]=[0.,1.]
    polygon=np.r_[inner*directions[:1],outer*directions,(inner*directions[:0:-1])]
    bcs=[]
    for i,(a,b) in enumerate(zip(polygon,np.roll(polygon,-1,axis=0))):
        if i==0:kind=['t','u'];value=[0.,0.]
        elif i==angular+1:kind=['u','t'];value=[0.,0.]
        else:
            edge=b-a;normal=np.array([edge[1],-edge[0]])/np.linalg.norm(edge)
            kind=['t','t'];value=(-pressure*normal).tolist() if i>angular+1 else [0.,0.]
        bcs.append(dict(type=kind,values=value))
    boundary_h=(outer-inner)/max(angular,radial) if boundary_h is None else boundary_h
    vertices,elements,bcs=polygon_boundary(polygon,bcs,max_length=boundary_h,grading=boundary_grading)
    material=dict(E=E,nu=nu)
    if plastic:material.update(model='mohr_coulomb',c=cohesion,phi_deg=0.,psi_deg=0.)
    spec=dict(name='cylinder',vertices=vertices,elements=elements,element_order=2,material=material,boundary_conditions=bcs)
    if plastic:
        if isinstance(radial_grading,bool) or not isinstance(radial_grading,Real) or not np.isfinite(radial_grading) or radial_grading<1:
            raise ValueError('Radial grading must be finite and at least one.')
        radii=np.linspace(inner,outer,radial+1)
        if inner_band_rings is not None:
            if type(inner_band_rings) is not int or not 0<inner_band_rings<radial or radial_grading!=1:
                raise ValueError('Inner-band refinement requires two nonempty uniform radial intervals.')
            split=inner+.25*(outer-inner)
            radii=np.r_[np.linspace(inner,split,inner_band_rings+1),np.linspace(split,outer,radial-inner_band_rings+1)[1:]]
        elif radial_grading!=1:
            radii=inner+(outer-inner)*np.linspace(0.,1.,radial+1)**radial_grading
        if np.any(np.diff(radii)<=0):raise ValueError('Grading collapses distinct cylinder rings at this precision.')
        supports=[]
        for a,b in zip(radii[:-1],radii[1:]):
            for k in range(angular):
                v=np.array([a*directions[k],b*directions[k],b*directions[k+1],a*directions[k+1]])
                supports.append(dict(vertices=v.tolist(),id=f'ring:{len(supports)}'))
        spec['plastic_support']=supports
    return dict(dimension=2,state='plane_strain',regions=[spec],solver=dict(backend='dense'),
                nonlinear=dict(method='reduced_lu',max_unknowns=6000),load_steps=[1.],integration=dict(boundary_order=32,self_order=96))


def cylinder_reference(radii,pressure,*,inner=1.,outer=2.,cohesion=10.,E=30000.,nu=.3):
    """Axisymmetric small-strain associated Tresca quarter-cylinder reference.

    Equilibrium d(sr)/dr+(sr-st)/r=0 and st-sr=2c in plastic material
    give p=2c log(rp/a)+c(1-rpﾂｲ/bﾂｲ). Plane strain with sigma_z
    intermediate implies eps_p,z=0. Integrating incompressibility of plastic
    strain determines u; no production BEM/material/source routine is called.
    """
    r=np.atleast_1d(np.asarray(radii,float))
    if not np.isfinite([pressure,inner,outer,cohesion,E,nu]).all() or not 0<inner<outer or cohesion<=0 or E<=0 or not -1<nu<.5:
        raise ValueError('Finite positive cylinder geometry, modulus and cohesion; -1<nu<.5 required.')
    if not np.isfinite(r).all() or np.any(r<inner) or np.any(r>outer) or pressure<0:raise ValueError('Reference points must lie in the annulus.')
    yield_pressure=cohesion*(1-inner**2/outer**2);limit=2*cohesion*np.log(outer/inner)
    if pressure>=limit:raise ValueError('Cylinder reference has no uniquely determined finite displacement at/above the limit pressure.')
    rp=inner if pressure<=yield_pressure else brentq(lambda z:2*cohesion*np.log(z/inner)+cohesion*(1-z*z/outer**2)-pressure,inner,outer)
    A=pressure*inner**2/(outer**2-inner**2) if rp==inner else cohesion*rp**2/outer**2
    B=A*outer**2;sr=A-B/r**2;st=A+B/r**2;sz=nu*(sr+st)
    u=(1+nu)/E*((1-2*nu)*A*r+B/r)
    active=r<rp
    if np.any(active):
        z=r[active];s=2*cohesion*np.log(z/inner)-pressure
        sr[active]=s;st[active]=s+2*cohesion;sz[active]=nu*(2*s+2*cohesion)
        # u'+u/r = (1+nu)(1-2nu)/E * (2 sr+2c).
        # Primitive of r*(2 sr+2c) is rﾂｲ*sr for sr'=2c/r.
        urp=(1+nu)/E*((1-2*nu)*A*rp+B/rp)
        srp=2*cohesion*np.log(rp/inner)-pressure
        factor=(1+nu)*(1-2*nu)/E
        u[active]=(rp*urp+factor*(z*z*s-rp*rp*srp))/z
    return dict(radial_stress=sr,hoop_stress=st,axial_stress=sz,radial_displacement=u,
                plastic_radius=float(rp),first_yield_pressure=float(yield_pressure),limit_pressure=float(limit))


def split_virgin_support(spec):
    if spec.get('degree',0)!=0:raise ValueError('Virgin P0 support required for midpoint subdivision.')
    v=np.array(spec['vertices']);mid=v+.5*(np.roll(v,-1,axis=0)-v)
    if len(v)==3:
        pieces=[[v[i],mid[i],mid[i-1]] for i in range(3)]+[mid]
    elif len(v)==4:
        center=v.mean(axis=0)
        pieces=[[v[i],mid[i],center,mid[i-1]] for i in range(4)]
    else:raise ValueError('Expected convex triangle or quadrilateral.')
    return [dict(id=f"{spec['id']}/{j}",vertices=np.asarray(piece).tolist()) for j,piece in enumerate(pieces)]


def corner_partition(specs, levels, corner=(16.,4.),core_radius=0.):
    """Bisect each edge near the reentrant vertex; only virgin points are used."""
    if not isinstance(levels,int) or isinstance(levels,bool) or not 0<=levels<=8:
        raise ValueError("Expected corner subdivision level in 0..8.")
    corner = np.asarray(corner,float)
    if corner.shape!=(2,) or not np.isfinite(corner).all():raise ValueError('Expected a finite 2D corner.')
    if isinstance(core_radius,bool) or not isinstance(core_radius,Real) or not np.isfinite(core_radius) or core_radius<0:
        raise ValueError('Expected nonnegative finite corner-core radius.')
    for _ in range(levels):
        refined = []
        for spec in specs:
            v = np.array(spec['vertices'])
            edges = np.roll(v, -1, axis=0) - v
            diameter = np.linalg.norm(edges, axis=1).max()
            if np.min(np.linalg.norm(v - corner, axis=1)) > core_radius+.35 * diameter:
                refined.append(spec)
                continue
            refined.extend(split_virgin_support(spec))
        specs = refined
    return specs


def slope_case(manifest,case_id,boundary_h=2.,support_h=4.,boundary_grading=1.):
    if manifest.get('kind')!='benchmark_manifest_not_solver_input':raise ValueError('Fixed SRM manifest required.')
    cases={r['id']:r for r in manifest['cases']}
    if case_id not in cases:raise ValueError('Unknown fixed SRM case.')
    case=cases[case_id];polygon=np.asarray(manifest['vertices'],float)
    edge_bcs=[dict(type=e['type'],values=e['values']) for e in manifest['edges']]
    vertices,elements,bcs=polygon_boundary(polygon,edge_bcs,boundary_h,grading=boundary_grading)
    material=copy.deepcopy(manifest['material']);material.update(c=case['c'],phi_deg=case['phi_deg'])
    spec=dict(name=case_id,vertices=vertices,elements=elements,element_order=2,material=material,
              boundary_conditions=bcs,plastic_support=polygon_grid_supports(polygon,support_h))
    return dict(dimension=2,state=manifest['state'],regions=[spec],gravity_direction=manifest['gravity_direction'],
                solver=dict(backend='dense'),nonlinear=dict(method='reduced_lu',max_unknowns=6000),
                load_steps=[.1,.25,.5,.75,1.],integration=dict(boundary_order=32,self_order=96))


def strip_footing_model(half_width=1.,far_width=8.,depth=4.,settlement=.01,*,boundary_h=.5,support_h=1.,boundary_grading=3.,cohesion=10.,E=30000.,nu=.3):
    """Weightless rough strip punch, half symmetry in a closed finite box.

    The half-space target is (pi+2)*c. Finite-domain size, boundary/support
    refinement, settlement branch and plastic mechanism must be converged
    before comparing with that target. No contact or half-space kernel is used.
    """
    if not np.isfinite([half_width,far_width,depth,settlement,cohesion,E,nu]).all() or not 0<half_width<far_width or min(depth,settlement,cohesion,E)<=0 or not -1<nu<.5:
        raise ValueError('Positive finite footing dimensions, settlement, cohesion and elastic modulus required.')
    polygon=np.array([[0.,-depth],[far_width,-depth],[far_width,0.],[half_width,0.],[0.,0.]])
    edge_bcs=[dict(type=['u','u'],values=[0.,0.]),dict(type=['u','t'],values=[0.,0.]),
              dict(type=['t','t'],values=[0.,0.]),dict(type=['u','u'],values=[0.,-settlement]),dict(type=['u','t'],values=[0.,0.])]
    v,e,bc=polygon_boundary(polygon,edge_bcs,boundary_h,boundary_grading)
    return dict(dimension=2,state='plane_strain',regions=[dict(name='rough_strip',vertices=v,elements=e,element_order=2,
                material=dict(E=E,nu=nu,gamma=0.,model='mohr_coulomb',c=cohesion,phi_deg=0.,psi_deg=0.),
                boundary_conditions=bc,plastic_support=polygon_grid_supports(polygon,support_h))],
                solver=dict(backend='dense'),nonlinear=dict(method='reduced_lu',max_unknowns=6000),
                load_steps=[.1,.25,.5,.75,1.],integration=dict(boundary_order=32,self_order=96))
