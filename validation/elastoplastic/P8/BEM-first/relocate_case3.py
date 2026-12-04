"""Fixed-N, fixed-boundary virgin P0 experiments for P8-B4R."""
import argparse
import copy
import hashlib
import json
from pathlib import Path
import time

import numpy as np
import psutil
from scipy.stats import qmc
from threadpoolctl import threadpool_limits
from refine_corner import HERE,ROOT,SupportCell,StrengthReduction,solver_provenance,validate_polygon_partition


def read(path):return json.loads(path.read_text(encoding='utf-8'))
def write(path,data):path.write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf-8',newline='\n')
def digest(path):return hashlib.sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest()


def freeze(root):
    root.mkdir(parents=True,exist_ok=False)
    base=HERE/'refinement/Case3-corrected-L5'
    audit=base/'support_monitor'
    meta=read(audit/'report.json');frames=read(audit/'frames.json')
    model=read(base/'input.json');spec=model['regions'][0];cells=spec['plastic_support']
    assert meta['owner_cells']==np.repeat(np.arange(len(cells)),12).tolist()
    xyz=np.array(meta['points']).reshape(-1,12,2)
    error=np.max([f['relative_errors'] for f in frames],axis=0).reshape(-1,12)
    write(root/'design.json',dict(points=xyz[:,:4].tolist(),maximum_by_point=error[:,:4].tolist(),rule='Gauss; four points per original support'))
    fixed=read(base/'holdout/report.json')['points']
    dense=xyz[:,4:].reshape(-1,2)
    rng=qmc.Halton(2,scramble=True,seed=62641)
    xy=rng.random(180)*[20.,10.]
    domain=xy[xy[:,1]<np.clip(20.-xy[:,0],4.,10.)]
    polar=qmc.Halton(2,scramble=True,seed=62642).random(128)
    direction=2*np.pi*polar[:,1]
    ring=[16.,4.]+np.exp(np.log(.015)+polar[:,:1]*np.log(1.6/.015))*np.column_stack((np.cos(direction),np.sin(direction)))
    ring=ring[ring[:,1]<np.clip(20.-ring[:,0],4.,10.)]
    write(root/'holdout.json',dict(points=np.vstack((fixed,dense,domain,ring)).tolist(),fixed50=50,existing_independent=len(dense),
                                  new_domain=len(domain),new_corner=len(ring),seeds=[62641,62642]))
    geom=read(ROOT/'docs/elastoplastic_bem/srm_cases_1_4.json')['vertices']
    baseline={}
    for label in ('Case3-fixed-L4-corrected','Case3-corrected-L5'):
        src=HERE/'refinement'/label
        baseline[label]={n:digest(src/n) for n in ('input.json','accepted.json','physical.json','holdout/frames.json')}
    write(root/'frozen.json',dict(base=base.relative_to(ROOT).as_posix(),geometry=geom,baseline=baseline,design_hash=digest(root/'design.json'),
                                 independent_hash=digest(root/'holdout.json'),source=solver_provenance(__file__)))


def quality(vertices):
    edges=np.roll(vertices,-1,axis=0)-vertices
    previous=-np.roll(edges,1,axis=0)
    cosine=np.sum(previous*edges,axis=1)/(np.linalg.norm(edges,axis=1)*np.linalg.norm(previous,axis=1))
    area2=np.sum((vertices[:,0]-vertices[0,0])*np.roll(vertices[:,1]-vertices[0,1],-1)-(vertices[:,1]-vertices[0,1])*np.roll(vertices[:,0]-vertices[0,0],-1))
    turns=edges[:,0]*np.roll(edges[:,1],-1)-edges[:,1]*np.roll(edges[:,0],-1)
    return np.rad2deg(np.arccos(np.clip(cosine,-1,1))).min(),area2/np.linalg.norm(edges,axis=1).sum(),turns.min()


def relocate(model,design,polygon,mode):
    model=copy.deepcopy(model);specs=model['regions'][0]['plastic_support']
    vertices=[np.array(s['vertices']) for s in specs];cells=[SupportCell(v) for v in vertices]
    train=np.array(design['points']);errors=np.array(design['maximum_by_point'])
    density=1.+np.minimum(errors/.01,10.)
    targets=np.sum(train*density[:,:,None],axis=1)/density.sum(axis=1)[:,None]
    centers=np.array([c.center for c in cells])
    if mode=='R1':
        for s,x in zip(specs,centers+.65*(targets-centers)):s['virgin_collocation_point']=x.tolist()
    elif mode in ('R2','R3'):
        # Identify coincident mesh vertices. Freeze the domain boundary and
        # every nonconforming edge, including its hanging nodes and endpoints.
        keys=sorted({tuple(np.round(p,11)) for v in vertices for p in v})
        points=np.array(keys);ids={key:i for i,key in enumerate(keys)}
        owners=[[] for p in points];blocked=np.zeros(len(points),bool)
        def on_edge(a,b):
            span=b-a;t=((points-a)@span)/(span@span)
            return (np.linalg.norm(points-a-t[:,None]*span,axis=1)<2e-10)&(t>=-1e-10)&(t<=1+1e-10)
        for a,b in zip(polygon,np.roll(polygon,-1,axis=0)):blocked|=on_edge(a,b)
        for j,v in enumerate(vertices):
            for a,b in zip(v,np.roll(v,-1,axis=0)):
                owners[ids[tuple(np.round(a,11))]].append(j)
                mask=on_edge(a,b)
                if mask.sum()>2:blocked|=mask
        displacements=np.zeros_like(points)
        for i,adjacent in enumerate(owners):
            if blocked[i]:continue
            indexes=np.array(adjacent)
            weights=density[indexes].mean(axis=1)-1
            if weights.max()<.05:continue
            x=points[i]
            shift=np.average(targets[indexes]-x,axis=0,weights=1+weights)
            if mode=='R3':
                # Principal error-gradient direction from design samples only.
                metric=np.eye(2)
                for j in adjacent:
                    A=train[j]-train[j].mean(axis=0)
                    g=np.linalg.lstsq(A,errors[j]-errors[j].mean(),rcond=None)[0]
                    n=np.linalg.norm(g)
                    if n>1e-12:
                        direction=g/n;metric+=min(4.,weights[adjacent.index(j)])*np.outer(direction,direction)
                shift=metric@shift/np.linalg.eigvalsh(metric)[-1]
            spacing=min(np.linalg.norm(v-x,axis=1)[np.linalg.norm(v-x,axis=1)>2e-10].min() for v in (vertices[j] for j in adjacent))
            displacements[i]=shift*min(.5,.18*spacing/max(1e-30,np.linalg.norm(shift)))
        for j,(s,v) in enumerate(zip(specs,vertices)):
            moved=v+np.array([displacements[ids[tuple(np.round(p,11))]] for p in v])
            old,new=quality(v),quality(moved)
            if new[2]<=0 or new[0]<min(10.,.8*old[0]) or new[1]<.7*old[1]:raise ValueError('Relocation violated the cell quality floor.')
            s['vertices']=moved.tolist()
    else:raise ValueError('Expected R1, R2, or R3.')
    after=[SupportCell(s['vertices']) for s in specs]
    coverage=validate_polygon_partition(polygon,after)
    locations=np.array([s.get('virgin_collocation_point',c.center) for s,c in zip(specs,after)])
    for c,x in zip(after,locations):
        assert np.max((x-c.vertices[0])@c.equations[:,:2].T+c.equations[:,2])<-1e-10*c.scale
    return model,dict(points_before=centers.tolist(),points_after=locations.tolist(),moved_states=int(np.sum(np.linalg.norm(locations-centers,axis=1)>1e-12)),
                      minimum_angle_degrees=min(quality(c.vertices)[0] for c in after),minimum_area_over_semiperimeter=min(quality(c.vertices)[1] for c in after),
                      positive_weights=bool(all(c.measure>0 for c in after)),constant_moment=sum(c.measure for c in after),coverage=coverage)


def run(root,mode,boundary_bundle=None,out=None):
    frozen=read(root/'frozen.json');base=ROOT/frozen['base'];out=out or root/mode;out.mkdir(exist_ok=False)
    for name,h in frozen['baseline'][base.name].items():assert digest(base/name)==h
    assert digest(root/'design.json')==frozen['design_hash']
    before=read(base/'input.json');start=time.perf_counter()
    model,layout=relocate(before,read(root/'design.json'),np.array(frozen['geometry']),mode)
    for k in before['regions'][0]:
        if k!='plastic_support':assert before['regions'][0][k]==model['regions'][0][k]
    assert len(before['regions'][0]['plastic_support'])==len(model['regions'][0]['plastic_support'])
    write(out/'input.json',model);write(out/'layout.json',layout)
    write(out/'provenance.json',solver_provenance(__file__))
    path=read(base/'holdout/frames.json')
    solver=StrengthReduction(model,path[0]['strength_factor'],boundary_bundle=boundary_bundle);state=solver.initial_state();physical=[]
    try:
        for target in path:
            g=target['gravity_load_factor'];F=target['strength_factor'];parent=state.fingerprint()
            trial=solver.trial_gravity(g,state) if g>state.current.coupled.factor else solver.trial_strength(F,state)
            assert parent==state.fingerprint()
            state=solver.commit(state,trial);physical.append(trial.report)
            write(out/'accepted.json',state.to_dict());write(out/'physical.json',physical)
            print(f'{mode} accepted g={g}',flush=True)
        status='ACCEPTED_MATCHED_PREFIX';detail=None
    except Exception as exc:
        assert parent==state.fingerprint()
        status='REJECTED';detail=dict(code=getattr(exc,'code',type(exc).__name__),error=str(exc),report=getattr(exc,'report',{}))
    write(out/'run.json',dict(status=status,detail=detail,accepted=len(physical),seconds=time.perf_counter()-start,
         process_peak_bytes=getattr(psutil.Process().memory_info(),'peak_wset',None),states=solver.problem.m,coefficients=solver.problem.np,boundary_dof=solver.problem.n,
         reused_boundary=boundary_bundle is not None,Fs=None))
    return solver.problem.boundary_bundle


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['freeze','R1','R2','R3','cached-series'])
    args=p.parse_args();root=HERE/'r_adaptivity'
    with threadpool_limits(1):
        if args.mode=='freeze':freeze(root)
        elif args.mode=='cached-series':
            bundle=None;series=root/'cached-series';series.mkdir(exist_ok=False)
            for mode in ('R1','R2','R3'):bundle=run(root,mode,bundle,series/mode)
        else:run(root,args.mode)
