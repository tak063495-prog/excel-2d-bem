"""Tighten only field quadrature at an unchanged Case3 checkpoint."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from probe_case_corners import AdaptiveSolver, Mesh, Material, PolynomialPatch, QuadraturePolicy
from probe_case_corners import SupportCell, compact_fields, decode
from elasticbem.constitutive_mc import MCParameters


def run(points, output):
    folder = HERE.parents[1]/"Case3_typed_continuation"
    model = json.loads((folder/"input.json").read_text())
    frame = json.loads((folder/"accepted.json").read_text())["frames"][-1]
    xyz = np.asarray(json.loads(points.read_text())["points"])
    spec = model["regions"][0]
    m = spec["material"]
    F = frame["strength_factor"]
    strength = MCParameters(m["E"], m["nu"], m["c"]/F,
                            float(np.rad2deg(np.arctan(np.tan(np.deg2rad(m["phi_deg"]))/F))),
                            m["psi_deg"])
    mesh = Mesh(spec["vertices"], spec["elements"], 2, 2, model["integration"])
    mat = Material(E=m["E"], nu=m["nu"], gamma=m["gamma"], dimension=2,
                   state=model["state"], log_reference=m.get("log_reference",mesh.scale))
    u,t = decode(mesh,spec,frame)
    mesh.plastic_sources = []
    for s,history in zip(spec["plastic_support"],frame["coupled"]["plastic_states"], strict=True):
        patch = PolynomialPatch(SupportCell(s["vertices"]), 0)
        eigenstress = strength.elastic.stress(np.asarray(history["plastic_strain"]))
        if np.any(eigenstress):
            mesh.plastic_sources.append((patch.cell,patch.polynomial(eigenstress[None])))
    evaluator = object.__new__(AdaptiveSolver)
    observations = []
    for factor in (1.,.1):
        evaluator.policy = QuadraturePolicy(displacement_tol=1e-9*factor,
                                            stress_tol=1e-4*factor,
                                            max_points=2000000, batch_far_2d=True)
        observations.append(compact_fields(evaluator,xyz,mesh,mat,u,t))
    u0,s0,e0 = observations[0]
    u1,s1,e1 = observations[1]
    scale = np.maximum(max(1.,strength.c),np.linalg.norm(s1,axis=(1,2)))
    residual = np.maximum(0.,(np.linalg.eigvalsh(s1)[:,::-1] @ strength.yield_normals.T
                             -strength.intercept).max(axis=1))/scale
    report = dict(F=F, points=len(xyz), archived_frame=frame["coupled"]["fingerprint"],
                  points_sha256=hashlib.sha256(points.read_bytes()).hexdigest(),
                  normalized_stress_difference_max=float(np.max(np.linalg.norm(s1-s0,axis=(1,2))/scale)),
                  displacement_difference_max_m=float(np.max(np.linalg.norm(u1-u0,axis=1))),
                  original_max_component_stress_quadrature_estimate_kPa=float(np.max(np.asarray(e0)[:,2:])),
                  tightened_max_component_stress_quadrature_estimate_kPa=float(np.max(np.asarray(e1)[:,2:])),
                  tightened_max_normalized_yield_violation=float(np.max(residual)),
                  tightened_count_domain_above_one_percent=int(np.count_nonzero(residual[23:]>.01)),
                  scope="Field quadrature on fixed boundary traces and plastic sources; assembly error is excluded.")
    output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("points",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    with threadpool_limits(1):
        run(args.points,args.output)
