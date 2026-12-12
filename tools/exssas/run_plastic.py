"""Bonded continuum strength-reduction trials, including bulk plastic sources."""
import argparse,json,math,sys,time
from pathlib import Path
import numpy as np
from shapely.geometry import Polygon
from shapely.ops import unary_union
import triangle
from run_contact import contact_model
from exssas_ground import read_ground,write_json,free_face_bounds,layer_arguments,layer_overrides,layer_settings
from elasticbem.prescribed_plastic import PrescribedPlasticProblem
from elasticbem.elastoplastic import NonlinearError
from elasticbem.precision import json_safe

SURFACE_BOUND_ROUNDOFF = 1e-10


def plastic_partition(polygon,area):
    rings=[list(polygon.exterior.coords)[:-1],*[list(r.coords)[:-1] for r in polygon.interiors]]
    vertices=[];segments=[]
    for ring in rings:
        start=len(vertices);vertices.extend(ring)
        segments.extend((start+i,start+(i+1)%len(ring)) for i in range(len(ring)))
    point=polygon.representative_point();data=dict(vertices=np.asarray(vertices),segments=np.asarray(segments),regions=np.array([[point.x,point.y,1,area]]))
    if polygon.interiors:data['holes']=np.array([[p.x,p.y] for p in [Polygon(r).representative_point() for r in polygon.interiors]])
    mesh=triangle.triangulate(data,'pAaS20000')
    if 'triangles' not in mesh or len(mesh['vertices'])-len(vertices)>=20000:raise ValueError('Plastic support mesh budget or triangulation failed')
    supports=[mesh['vertices'][tri].tolist() for tri in mesh['triangles']]
    if any(Polygon(v).area>area*(1+1e-8) for v in supports):raise ValueError('Plastic support maximum area was not reached')
    return supports


def continuum_model(ground,*,factor=1.,young=10000.,poisson=.3,spacing=6.,cell_area=80.,max_unknowns=6000,cohesionless_area=None,surface_band=None,memory_mb=2048,flow='direct',surface_spacing=None,layer_materials=None,cell_splits=None):
    overrides = layer_overrides(ground, layer_materials, plastic=True)
    if flow == 'davis' and any(p.get('psi_deg', 0) for p in overrides.values()):
        raise ValueError('Davis requires zero original dilation')
    elastic = {k: {p: v for p, v in values.items() if p != 'psi_deg'}
               for k, values in overrides.items() if set(values)-{'psi_deg'}}
    if not math.isfinite(factor) or factor<=0 or not math.isfinite(cell_area) or cell_area<=0:raise ValueError('Positive finite strength factor and cell area required')
    if cohesionless_area is not None and (not math.isfinite(cohesionless_area) or cohesionless_area<=0):raise ValueError('Positive finite cohesionless cell area required')
    if flow not in ['direct','davis']:raise ValueError('Flow must be direct or davis')
    band=None
    if surface_band:
        if any(not math.isfinite(surface_band[k]) or surface_band[k]<=0 for k in ['depth','area']):raise ValueError('Positive surface band depth and area required')
        if any(i not in {s['id'] for s in ground['layers']} for i in surface_band['layers']):raise ValueError('Unknown surface material')
        d=surface_band['depth'];band=unary_union([Polygon([a,b,[b[0],b[1]-d],[a[0],a[1]-d]]) for a,b in zip(ground['ground'],ground['ground'][1:]) if b[0]>a[0]])
    refinement=None
    if surface_spacing is not None:
        if not math.isfinite(surface_spacing) or surface_spacing<=0:raise ValueError('Positive finite surface boundary spacing required')
        points=[]
        for bound in free_face_bounds(ground):
            a,b=np.asarray(bound['segment']);count=max(1,math.ceil(np.linalg.norm(b-a)/surface_spacing))
            if count>min(20000,max_unknowns//6):raise MemoryError('Surface boundary refinement point budget exceeded')
            points.extend((a+(b-a)*t).tolist() for t in np.linspace(0,1,count+1))
        if not points:raise ValueError('No eligible cohesionless free face for boundary refinement')
        refinement=[(points,surface_spacing,.5)]
    model,pieces=contact_model(ground,None,young=young,poisson=poisson,spacing=spacing,arc_spacing=1,body_patches=True,bonded_only=True,boundary_refinement=refinement,layer_materials=elastic)
    for spec,piece in zip(model['regions'],pieces):
        soil=ground['layers'][piece['owner']['layer']-1]
        phi=math.atan(math.tan(math.radians(soil['phi']))/factor);cohesion=soil['cohesion']/factor
        if flow=='davis':
            beta=math.cos(phi);cohesion*=beta;phi=math.atan(beta*math.tan(phi))
        dilation = overrides.get(str(soil['id']), {}).get('psi_deg', 0.)
        psi = math.degrees(math.atan(math.tan(math.radians(dilation))/factor))
        spec['material'].update(model='mohr_coulomb',c=cohesion,
            phi_deg=math.degrees(phi),psi_deg=math.degrees(phi) if flow=='davis' else psi,zero_psi_tension_apex=flow=='direct' and psi==0)
        ring=np.array(piece['vertices']);polygon=Polygon(ring)
        area=min(cell_area,cohesionless_area) if soil['cohesion']==0 and cohesionless_area is not None else cell_area
        parts=[(polygon,area)]
        if band is not None and soil['id'] in surface_band['layers']:
            parts=[]
            for geometry,limit in [(polygon.intersection(band),min(area,surface_band['area'])),(polygon.difference(band),area)]:
                candidates=[geometry] if geometry.geom_type=='Polygon' else list(getattr(geometry,'geoms',[]))
                parts.extend((p,limit) for p in candidates if p.geom_type=='Polygon' and p.area>0)
        supports=[v for part,limit in parts for v in plastic_partition(part,limit)]
        spec['plastic_support']=[dict(vertices=v) for v in supports]
    if cell_splits is not None:
        from cell_refinement import apply_splits
        apply_splits(model["regions"], cell_splits, max_unknowns)
    model.update(coupling_mode='prescribed_pressure',equilibrium_compatibility=True,solver=dict(backend='dense',memory_mb=memory_mb),
        nonlinear=dict(method='prescribed_reduced_lu',maxiter=100,tolerance=1e-12,max_unknowns=max_unknowns),
        load_steps=[*np.linspace(.1,1,10),*np.linspace(1.1,2,10)])
    return model


def interval_estimate(ground,factor,tolerance,flow='direct'):
    if flow not in ['direct','davis']:raise ValueError('Flow must be direct or davis')
    if not math.isfinite(factor) or factor<=0:raise ValueError('Positive finite strength factor required')
    key='davis_zero_psi_fs_upper_limit' if flow=='davis' else 'static_fs_upper_limit'
    values=[b[key] for b in free_face_bounds(ground)]
    upper=min(values,default=None)
    if upper is None or not math.isfinite(upper) or upper<=0 or not math.isfinite(tolerance) or tolerance<=0:
        raise ValueError('An eligible surface bound and positive interval tolerance are required')
    if factor>upper+SURFACE_BOUND_ROUNDOFF:raise ValueError('Passing trial exceeds the global surface bound')
    # Retain the actual trial Fs, but never serialize a reversed interval.
    lower=min(factor,upper)
    if upper-lower>tolerance+SURFACE_BOUND_ROUNDOFF:return None
    return dict(estimate=(lower+upper)/2,numerically_passing_factor=lower,accepted_trial_factor=factor,
                flow_model='Davis equivalent for original psi=0 (associated proxy)' if flow=='davis' else 'Direct layer dilation, default psi=0 with c=0 tension-apex completion',
                analytical_surface_upper=upper,width=upper-lower,
                qualified=False,interpretation='Convergence-based BEM estimate. The passing factor is not a rigorous lower bound; spatial refinement and flow-law assumptions must be checked.')


def advance_path(problem,state,targets,*,on_accept,on_reject,min_step=.00625):
    """Bisect unsuccessful load increments while preserving accepted history.

    Exhausting this numerical recovery reports unresolved, never collapse.
    """
    previous = None
    queue=list(map(float,targets))
    while queue:
        target=queue.pop(0)
        if target<=state.factor+1e-12:continue
        try:
            if previous is not None and isinstance(problem, PrescribedPlasticProblem):
                trial = problem.trial(target, state, previous=previous)
            else:
                trial = problem.trial(target, state)
        except Exception as error:
            on_reject(target,error,state)
            if not isinstance(error,NonlinearError) or error.code not in ['LINE_SEARCH_UNRESOLVED','NONLINEAR_LIMIT']:raise
            if target-state.factor<=min_step*(1+1e-10):raise
            queue[:0]=[(target+state.factor)/2,target]
            continue
        previous, state = state, problem.commit(state, trial)
        on_accept(state,trial)
    return state


def needs_branch_review(report):
    """A numerical root after a branch search cannot establish a unique path."""
    return (any(step.get("branch_review_required") for step in report.get("steps", ()))
            or any(row["trial"].get("branch_review_required") for row in report.get("strength_path", ())))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('workbook',type=Path)
    p.add_argument('--out',type=Path,required=True);p.add_argument('--fs',type=float,default=1.)
    p.add_argument('--spacing',type=float,default=6);p.add_argument('--cell-area',type=float,default=80)
    p.add_argument('--cohesionless-cell-area',type=float,help='Additional maximum support area in c=0 soils')
    p.add_argument('--surface-layer',nargs='+',type=int);p.add_argument('--surface-depth',type=float,default=.1);p.add_argument('--surface-area',type=float,default=.005)
    p.add_argument('--surface-spacing',type=float,help='Grade boundary panels toward eligible dry c=0 free faces')
    p.add_argument('--memory-mb',type=float,default=2048)
    p.add_argument('--young',type=float,default=10000);p.add_argument('--poisson',type=float,default=.3)
    p.add_argument('--flow',choices=['direct','davis'],default='direct')
    p.add_argument('--max-unknowns',type=int,default=6000)
    p.add_argument('--resume',type=Path,help='Prior result.json; exact model signature and physical residuals are checked')
    p.add_argument('--global-interval',action='store_true',help='Publish a clearly labelled estimate when the passing trial is within tolerance of an eligible surface bound')
    p.add_argument('--interval-tolerance',type=float,default=.005)
    layer_arguments(p, plastic=True)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False);ground=read_ground(a.workbook)
    if a.global_interval:interval_estimate(ground,a.fs,a.interval_tolerance,a.flow)
    band=dict(layers=a.surface_layer,depth=a.surface_depth,area=a.surface_area) if a.surface_layer else None
    settings=dict(young=a.young,poisson=a.poisson,spacing=a.spacing,cell_area=a.cell_area,max_unknowns=a.max_unknowns,
                  cohesionless_area=a.cohesionless_cell_area,surface_band=band,memory_mb=a.memory_mb,
                  flow=a.flow,surface_spacing=a.surface_spacing)
    layer_data = layer_settings(a)
    if layer_data: settings['layer_materials'] = layer_data
    model=continuum_model(ground,factor=a.fs,**settings)
    write_json(a.out/'model.json',model);start=time.perf_counter()
    print('Assembling',sum(len(r['elements'])*6 for r in model['regions']),'boundary DOF;',sum(len(r['plastic_support']) for r in model['regions']),'plastic cells',flush=True)
    try:problem=PrescribedPlasticProblem(model)
    except Exception as error:
        record=dict(status='UNRESOLVED_CONTINUUM_ASSEMBLY',global_safety_factor=None,error_code=getattr(error,'code',type(error).__name__),error=str(error),detail=getattr(error,'report',{}),seconds=time.perf_counter()-start)
        (a.out/'result.json').write_text(json.dumps(json_safe(record),indent=2),encoding='utf8');print(json.dumps(json_safe(record)),flush=True);return
    print('Assembled in',problem.assembly_seconds,'seconds',flush=True)
    problem.progress_callback=lambda report:(a.out/'progress.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    state=problem.initial_state();steps=[];rejections=[]
    if a.resume:
        old=json.loads(a.resume.read_text(encoding='utf-8-sig'));state=problem.restore(old['accepted_state']);steps=list(old.get('steps',[]))
    result=dict(source_sha256=ground['source']['sha256'],strength_factor=a.fs,flow_model=a.flow,global_safety_factor=None,steps=steps,
        run_settings=settings,
        requested_interval_tolerance=a.interval_tolerance,
        numerical_rejections=rejections,
        interpretation='A passing continuum trial is not itself a mesh-converged minimum safety factor.')
    def accepted(current,trial):
        steps.append(trial.report);result.update(status='LOAD_PATH_IN_PROGRESS',last_accepted_factor=current.factor,
            accepted_state=current.to_dict(),seconds=time.perf_counter()-start)
        (a.out/'result.json').write_text(json.dumps(json_safe(result),indent=2),encoding='utf8')
        print('Accepted',current.factor,'iterations',trial.report['iterations'],'physical',trial.report['constitutive_stress_residual'],'raw BIE',trial.report['raw_collocation_relative_max'],flush=True)
    def rejected(target,error,current):
        rejections.append(dict(target=target,parent_factor=current.factor,error_code=getattr(error,'code',type(error).__name__),error=str(error),detail=getattr(error,'report',{})))
        result.update(accepted_state=current.to_dict(),last_accepted_factor=current.factor,seconds=time.perf_counter()-start)
        (a.out/'result.json').write_text(json.dumps(json_safe(result),indent=2),encoding='utf8')
        print('Unresolved increment',target,'from',current.factor,getattr(error,'code',type(error).__name__),'; bisecting only within the numerical budget',flush=True)
    try:
        state=advance_path(problem,state,model['load_steps'],on_accept=accepted,on_reject=rejected)
        result['status']='CONVERGED_FIXED_STRENGTH_TRIAL'
        if needs_branch_review(result):
            result.update(status='UNRESOLVED_BRANCH_SELECTION', branch_review_required=True,
                          safety_factor_estimate=None)
        elif a.global_interval:
            estimate=interval_estimate(ground,a.fs,a.interval_tolerance,a.flow)
            result['safety_factor_interval']=estimate
            if estimate:
                result.update(status='CONVERGED_CONTINUUM_ESTIMATE',safety_factor_estimate=estimate['estimate'])
    except Exception as error:
        result.update(status='UNRESOLVED_CONTINUUM_TRIAL',global_safety_factor=None,error_code=getattr(error,'code',type(error).__name__),error=str(error),detail=getattr(error,'report',{}))
    result['assembly_seconds']=problem.assembly_seconds
    result.setdefault('accepted_state',state.to_dict())
    (a.out/'result.json').write_text(json.dumps(json_safe(result),indent=2),encoding='utf8');print(result['status'],flush=True)


if __name__=='__main__':main()
