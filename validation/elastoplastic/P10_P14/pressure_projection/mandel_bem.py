import argparse
from copy import copy

import numpy as np
from verify_hydro import region,support,insulated,constant
from elasticbem.poroelastic import LoadControlledPlate,PressureCell
from elasticbem.seepage import HydraulicRegion
from elasticbem.hydro_bem import FixedStressBEM
def main(resolution, monolithic):
    spec, faces = region('quarter',2,n=resolution,E=10.,nu=.25)
    spec['boundary_conditions']=[dict(elements=faces[i],type=(['u','t'] if i==0 else ['t','t'] if i==1 else ['t','u']),values=[0.,0.]) for i in range(4)]
    model=dict(dimension=2,regions=[spec],solver=dict(backend='dense'))
    plate=LoadControlledPlate(model,0,faces[3],1,-1.)
    mesh=plate.actions.regions[0]['mesh']
    bc=insulated(mesh)
    for e in faces[1]:bc[e]=('head',1.)
    cell=support(2)
    alpha,S=.85,.008
    # Hydrostatic reference also satisfies the unloaded rigid-plate resultant.
    unloaded=copy(plate)
    unloaded.resultant=0.
    base=unloaded.solve([[PressureCell(cell,{(0,0):4.905,(0,1):-9.81})]],[alpha])
    mat=plate.actions.regions[0]['mat']
    H=mat.lam+2*mat.mu
    c=alpha*(1-mat.lam/H)
    C=H-mat.lam**2/H
    p0=c/C/(S+alpha**2/H+c*c/C)
    problem=FixedStressBEM(plate,[HydraulicRegion(mesh,.05*9.81,bc)],(),[[cell]],[S],[alpha])
    def initial_strain(points):
        effective=base.evaluate(0,points)[2]
        return np.trace(effective,axis1=1,axis2=2)*(1-2*mat.nu)/mat.E-S*p0/alpha
    state=problem.state_from_fields([lambda x:9.81*(1-x[:,1])+p0],[initial_strain])
    answer=problem.advance(state,[constant(0.)],.03,monolithic=monolithic)
    print(answer.mass_balance)
if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--resolution", type=int, default=2)
    parser.add_argument("--monolithic", action="store_true")
    args = parser.parse_args()
    main(args.resolution, args.monolithic)
