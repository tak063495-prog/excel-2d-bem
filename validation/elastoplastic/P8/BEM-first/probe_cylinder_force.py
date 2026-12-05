"""Isolate the first, elastic load step of the 40-sector force-balance failure."""
import argparse
import numpy as np
from threadpoolctl import threadpool_limits
from relocate_case3 import HERE,read,write
from elasticbem.model import solve_model
from elasticbem.benchmarks import cylinder_model
from elasticbem.adaptive_boundary import align_boundary


def check(h):
    trial=read(HERE/'refinement/cylinder40-band/input.json')
    if h!=.02:
        trial=cylinder_model(40,24,boundary_h=h,boundary_grading=3.,inner_band_rings=20)
        trial,_=align_boundary(trial)
    spec=trial['regions'][0]
    spec['material']['model']='elastic'
    del spec['plastic_support']
    for bc in spec['boundary_conditions']:
        bc['values']=(.5*np.asarray(bc['values'])).tolist()
    trial['linear_solver']=dict(rtol=1e-12,maxiter=500,restart=100)
    regions,_,tt,result=solve_model(trial)
    if not result['converged']:raise ValueError(result)
    mesh=regions[0]['mesh'];s,w=mesh.regular_rule(32)
    force=np.zeros(2);scale=0.
    for e in range(mesh.ne):
        _,jac,_=mesh.geometry(e,s)
        tr=mesh.shape(s)@tt[0][mesh.nfield*e:mesh.nfield*(e+1)]
        force+=(w*jac)@tr
        scale+=(w*jac)@np.linalg.norm(tr,axis=1)
    return dict(boundary_h=h,boundary_elements=mesh.ne,force=force.tolist(),relative_force=float(np.linalg.norm(force)/scale),linear_solve=result)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--h',type=float,required=True)
    args=parser.parse_args()
    with threadpool_limits(1):row=check(args.h)
    write(HERE/f'refinement/cylinder40-elastic-h{args.h:g}.json',row)
    print(row['relative_force'])
