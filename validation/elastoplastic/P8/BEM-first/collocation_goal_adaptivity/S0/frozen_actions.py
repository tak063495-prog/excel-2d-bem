"""Evaluate Q, R and L separately at a frozen Case3 equilibrium."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
import sys

import numpy as np
from threadpoolctl import threadpool_limits

REPO=Path(__file__).resolve().parents[6]
sys.path.insert(0,str(REPO/"source/elastic_bem_unified"))
from elasticbem.analytic_sources2d import constant_source_displacement, constant_source_fields
from elasticbem.constitutive_mc import PlasticState
from elasticbem.elastoplastic import CoupledState, _elastic_strain
from elasticbem.precision import fields, QuadraturePolicy
from elasticbem.strength_reduction import StrengthReduction


def error(computed,reference):
    difference=computed-reference
    return dict(relative_l2=float(np.linalg.norm(difference)/max(1e-14,np.linalg.norm(reference))),
                absolute_max=float(np.max(abs(difference))))


def run(folder,output):
    model=json.loads((folder/"input.json").read_text())
    archive=json.loads((folder/"accepted.json").read_text())
    solver=StrengthReduction(model,archive["frames"][0]["strength_factor"])
    p=solver.problem
    frame=archive["frames"][-1]
    raw=frame["coupled"]
    state=CoupledState(raw["signature"],raw["boundary_unknown"],
                       tuple(PlasticState.from_dict(s) for s in raw["plastic_states"]),
                       tuple(raw["factors"]))
    p._check_parent(state)
    if state.fingerprint()!=raw["fingerprint"] or len(p.regions)!=1 or p.state!="plane_strain":
        raise ValueError("Expected the unmodified single-region Case3 checkpoint")
    r=p.regions[0]
    points=p._cell_points(p.region_cells[0])
    mat=replace(r["mat"],gamma=r["mat"].gamma*state.factor)
    xx, yy, xy = (0,0), (1,1), (0,1)
    def voigt(tensor):
        return np.column_stack([tensor[:,i,j] for i,j in (xx,yy,xy)]).ravel()

    q=p.plastic_vector(state.plastic_states)
    elastic_rhs = np.zeros_like(r["mesh"].x)
    source_strain = np.zeros((len(points),2,2))
    for cell,source in p.sources(state,0):
        elastic_rhs+=constant_source_displacement(r["mesh"].x,cell,source,mat)[0]
        source_strain+=constant_source_fields(points,cell,source,mat).strain
    u,t=p.boundary_fields(state)
    uv,stress,checks=fields(points,r["mesh"],mat,u[0],t[0],
                            QuadraturePolicy(stress_tol=1e-5,displacement_tol=1e-9,batch_far_2d=True))
    if not all(c["converged"] for c in checks):
        raise RuntimeError("Fresh boundary strain field was not certified")
    direct_boundary_strain=voigt(_elastic_strain(stress,mat))
    result=dict(F=frame["strength_factor"],checkpoint=state.fingerprint(),Fs=None,
                Q_displacement_over_length=error(p.Q@q,elastic_rhs.ravel()/p.length),
                R_strain=error(p.R@q,voigt(source_strain)),
                L_plus_gravity_strain=error(p.L@state.boundary_unknown+state.factor*p.known_strain,
                                            direct_boundary_strain),
                scope="Applied actions on the frozen state at the solve points. Q/R analytical direct references share the constant-source primitive; no off-node or operator-norm guarantee.")
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    with threadpool_limits(1):
        run(args.folder,args.output)
