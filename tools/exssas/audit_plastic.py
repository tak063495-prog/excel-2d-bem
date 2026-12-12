"""Replay a continuum trial and check effective yield away from cell centres.

Off-centre samples diagnose spatial error; they do not prove a global lower
bound. The original accepted-state checksum and all physical gates are checked.
"""
import argparse,json,time
from pathlib import Path
import numpy as np
from elasticbem.prescribed_plastic import PrescribedPlasticProblem
from elasticbem.precision import fields,QuadraturePolicy,json_safe


def audit(problem, state, *, fractions=(.4,)):
    """Replay stresses along centroid-to-vertex rays inside every plastic cell."""
    fractions = tuple(fractions)
    if (not fractions or not all(np.isfinite(f) and 0 < f < 1 for f in fractions)
            or len(set(fractions)) != len(fractions)):
        raise ValueError("Distinct sample fractions strictly inside (0, 1) required")
    checks=problem.certify(state);uu,tt=problem.boundary_fields(state)
    gravity,_=problem.components(state.factor);worst=None;maximum=0.;tested=0;regional=[];weighted_excess=weighted_area=0.
    for k,r in enumerate(problem.regions):
        ids=problem.region_cells[k]
        if not ids:continue
        points=[];owners=[]
        for i in ids:
            cell=problem.bindings[i][1];v=cell.vertices
            centre=np.mean(v,axis=0)
            for corner in v:
                for fraction in fractions:
                    points.append((1 - fraction) * centre + fraction * corner)
                    owners.append(i)
        points=np.asarray(points);mesh=r['mesh']
        import copy
        plain=copy.copy(mesh);plain.requires_body_patch_sources=False
        _,stress,reports=fields(points,plain,r['mat'],uu[k],tt[k],QuadraturePolicy(displacement_tol=1e-12,stress_tol=1e-7,max_points=2000000))
        if not all(x['converged'] for x in reports):raise RuntimeError('Off-centre boundary quadrature did not settle')
        _,body=problem._body(k,points);stress+=gravity*body
        for cell,P in problem.sources(state,k):stress+=problem._certify_source_stress(points,cell,P,r['mat'])
        if not np.isfinite(stress).all():
            raise ValueError("Non-finite off-centre stress")
        local_max=local_abs=0.;count=0
        for point,s,i in zip(points,stress,owners):
            material=problem.bindings[i][2];principal=np.linalg.eigvalsh(s)[::-1]
            violation=max(0.,float(np.max(material.yield_normals@principal-material.intercept)))
            normalized=violation/max(1.,material.c,np.linalg.norm(s));tested+=1
            local_max=max(local_max,normalized);local_abs=max(local_abs,violation);count+=normalized>.01
            weight=problem.bindings[i][1].measure/(len(problem.bindings[i][1].vertices)*len(fractions))
            weighted_excess+=weight*violation;weighted_area+=weight
            if normalized>maximum:
                maximum=normalized;worst=dict(region=k,cell=i,point=point.tolist(),yield_excess_kPa=violation,effective_stress=s.tolist())
        regional.append(dict(region=k,samples=len(points),samples_above_one_percent=count,maximum_normalized_yield_excess=local_max,maximum_yield_excess_kPa=local_abs))
    if not tested or weighted_area <= 0:
        raise ValueError("Spatial validation requires at least one plastic cell")
    return dict(accepted_state_checks=checks,offcentre_samples=tested,sample_fractions=fractions,maximum_normalized_yield_excess=maximum,worst=worst,
                regions=regional,area_weighted_mean_yield_excess_kPa=weighted_excess/weighted_area,
                interpretation='Spatial discretization diagnostic, not a certified static lower bound.')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder',type=Path);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--fractions', type=float, nargs='+', default=[.4], help='Fractions from each cell centre towards each vertex')
    a=p.parse_args()
    start=time.perf_counter();model=json.loads((a.folder/'model.json').read_text(encoding='utf-8-sig'));result=json.loads((a.folder/'result.json').read_text(encoding='utf-8-sig'))
    problem=PrescribedPlasticProblem(model);state=problem.restore(result['accepted_state'])
    report=audit(problem,state,fractions=a.fractions);report.update(seconds=time.perf_counter()-start,strength_factor=result['strength_factor'],path_factor=state.factor)
    a.out.write_text(json.dumps(json_safe(report),indent=2),encoding='utf8');print(json.dumps(json_safe({k:v for k,v in report.items() if k not in ['worst','accepted_state_checks','regions']})))


if __name__=='__main__':main()
