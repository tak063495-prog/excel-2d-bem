"""Freeze geometry-only interface pairs and recount independently replayed traction."""
import argparse
import numpy as np
from localization_diagnostics import HERE,OUT,read,write


def prepare():
    cells=read(HERE/'refinement/Case3-corrected-L5/input.json')['regions'][0]['plastic_support']
    edges={}
    for i,s in enumerate(cells):
        v=np.array(s['vertices'])
        for a,b in zip(v,np.roll(v,-1,axis=0)):
            key=tuple(sorted((tuple(a),tuple(b))))
            edges.setdefault(key,[]).append(i)
    shared=[]
    for edge,ids in edges.items():
        if len(ids)!=2:continue
        a,b=np.array(edge);mid=(a+b)/2;length=np.linalg.norm(b-a)
        shared.append((np.linalg.norm(mid-[16.,4.]),a,b,ids,length))
    shared.sort(key=lambda x:x[0]);points=[];metadata=[]
    for _,a,b,ids,length in shared[:6]:
        mid=(a+b)/2;n=np.array([-(b-a)[1],(b-a)[0]])/length
        for fraction in [.01,.001,.0001]:
            d=fraction*length
            points.extend([mid-d*n,mid+d*n])
            metadata.append(dict(cells=ids,normal=n.tolist(),midpoint=mid.tolist(),distance=d))
    write(OUT/'L0/interface_points.json',dict(points=np.array(points).tolist(),pairs=metadata,
          rule='Six closest exactly shared edges to the reentrant corner, selected by geometry only.'))


def report():
    meta=read(OUT/'L0/interface_points.json');audit=read(OUT/'L0/interface_fields/report.json')
    assert audit['parent_preserved'] and audit['complete_accepted_path_replayed']
    frames=read(OUT/'L0/interface_fields/frames.json');rows=[]
    for frame in frames:
        stress=np.array(frame['stress']);jumps=[]
        for k,pair in enumerate(meta['pairs']):
            a,b=stress[2*k:2*k+2,:2,:2];n=np.array(pair['normal'])
            jumps.append(dict(**pair,traction_jump_kPa=((b-a)@n).tolist(),
                         normalized_jump=float(np.linalg.norm((b-a)@n)/max(1.,np.linalg.norm(a),np.linalg.norm(b)))))
        rows.append(dict(step=frame['step'],gravity=frame['gravity_load_factor'],F=frame['strength_factor'],pairs=jumps))
    write(OUT/'L0/interface_report.json',dict(frames=rows,scope='Finite-distance total stress traction differences at six artificial interfaces. No extrapolated continuity certificate.',
          parent_preserved=True,maximum_independent_consistency_error=audit['maximum_relative_error']))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--prepare',action='store_true');args=parser.parse_args()
    if args.prepare:prepare()
    else:report()
