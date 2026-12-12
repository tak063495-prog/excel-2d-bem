"""Replay a continuum trial and check effective yield away from cell centres.

Off-centre samples diagnose spatial error; they do not prove a global lower
bound. The original accepted-state checksum and all physical gates are checked.
"""
import argparse,copy,json,time
from pathlib import Path
import numpy as np
from elasticbem.prescribed_plastic import PrescribedPlasticProblem
from elasticbem.precision import fields,QuadraturePolicy,json_safe


def _locate_probes(problem, retained_points):
    """Find a unique strict interior owner after a change of partition."""
    probes = {}
    for xy in retained_points:
        point = np.asarray(xy, dtype=float)
        if point.shape != (2,) or not np.isfinite(point).all():
            raise ValueError("Invalid retained spatial point")
        owners = []
        for i, (_, cell, _) in enumerate(problem.bindings):
            d = (point-cell.vertices[0]) @ cell.equations[:, :2].T + cell.equations[:, 2]
            if np.max(d) < -1e-10*cell.scale:
                owners.append(i)
        if len(owners) != 1:
            raise ValueError("Retained point must lie strictly inside one plastic cell")
        probes.setdefault(owners[0], []).append(point)
    return probes


def _excess(material, stress):
    principal = np.linalg.eigvalsh(stress)[::-1]
    value = max(0., float(np.max(material.yield_normals @ principal-material.intercept)))
    return value, value/max(1., material.c, np.linalg.norm(stress))


def audit(problem, state, *, fractions=(.4, .75), retained_points=()):
    """Test cell-interior stresses and recheck peak sites from coarser meshes."""
    fractions = tuple(fractions)
    if (not fractions or not all(np.isfinite(f) and 0 < f < 1 for f in fractions)
            or len(set(fractions)) != len(fractions)):
        raise ValueError("Distinct sample fractions strictly inside (0, 1) required")
    probes = _locate_probes(problem, retained_points)
    checks = problem.certify(state)
    uu, tt = problem.boundary_fields(state)
    gravity, _ = problem.components(state.factor)
    worst = None
    maximum = regular_max = centre_max = weighted_excess = weighted_area = 0.
    tested = 0
    regional, retained = [], []
    indicators = np.zeros(len(problem.bindings))
    policy = QuadraturePolicy(displacement_tol=1e-12, stress_tol=1e-7, max_points=2000000)
    for k, r in enumerate(problem.regions):
        ids = problem.region_cells[k]
        if not ids:
            continue
        points, owners = [], []
        for i in ids:
            _, cell, material = problem.bindings[i]
            centre_max = max(centre_max, _excess(material, state.plastic_states[i].stress)[1])
            weight = cell.measure / (len(cell.vertices)*len(fractions))
            for corner in cell.vertices:
                for fraction in fractions:
                    points.append((1-fraction)*cell.center + fraction*corner)
                    owners.append((i, weight))
            for site in probes.get(i, []):
                points.append(site)
                # Repeated peak sites affect acceptance, never the area average.
                owners.append((i, 0.))
        points = np.asarray(points)
        plain = copy.copy(r["mesh"])
        plain.requires_body_patch_sources = False
        _, stress, reports = fields(points, plain, r["mat"], uu[k], tt[k], policy)
        if not all(x["converged"] for x in reports):
            raise RuntimeError("Off-centre boundary quadrature did not settle")
        _, body = problem._body(k, points)
        stress += gravity*body
        for cell, polynomial in problem.sources(state, k):
            stress += problem._certify_source_stress(points, cell, polynomial, r["mat"])
        if not np.isfinite(stress).all():
            raise ValueError("Non-finite off-centre stress")
        local_max = local_abs = 0.
        count = 0
        for point, s, (i, weight) in zip(points, stress, owners, strict=True):
            violation, normalized = _excess(problem.bindings[i][2], s)
            tested += 1
            local_max = max(local_max, normalized)
            local_abs = max(local_abs, violation)
            count += normalized > .01
            indicators[i] = max(indicators[i], normalized)
            if weight:
                weighted_excess += weight*violation
                weighted_area += weight
                regular_max = max(regular_max, normalized)
            else:
                retained.append(dict(region=k, cell=i, point=point.tolist(),
                                     normalized_yield_excess=normalized, yield_excess_kPa=violation))
            if normalized > maximum:
                maximum = normalized
                worst = dict(region=k, cell=i, point=point.tolist(), yield_excess_kPa=violation,
                             effective_stress=s.tolist(), retained=not weight)
        regional.append(dict(region=k, samples=len(points), samples_above_one_percent=count,
                             maximum_normalized_yield_excess=local_max, maximum_yield_excess_kPa=local_abs))
    if not tested or weighted_area <= 0:
        raise ValueError("Spatial validation requires at least one plastic cell")
    return dict(accepted_state_checks=checks, offcentre_samples=tested, sample_fractions=fractions,
                maximum_normalized_yield_excess=maximum, worst=worst, regions=regional,
                centroid_maximum_normalized_yield_excess=centre_max,
                regular_maximum_normalized_yield_excess=regular_max, retained_points=retained,
                cell_maximum_normalized_yield_excess=indicators.tolist(),
                area_weighted_mean_yield_excess_kPa=weighted_excess/weighted_area,
                interpretation="Spatial discretization diagnostic, not a certified static lower bound.")


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder',type=Path);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--fractions', type=float, nargs='+', default=[.4, .75], help='Fractions from each cell centre towards each vertex')
    a=p.parse_args()
    start=time.perf_counter();model=json.loads((a.folder/'model.json').read_text(encoding='utf-8-sig'));result=json.loads((a.folder/'result.json').read_text(encoding='utf-8-sig'))
    problem=PrescribedPlasticProblem(model);state=problem.restore(result['accepted_state'])
    sites = [row['point'] for row in result.get('spatial_audit', {}).get('retained_points', [])]
    report=audit(problem,state,fractions=a.fractions,retained_points=sites);report.update(seconds=time.perf_counter()-start,strength_factor=result['strength_factor'],path_factor=state.factor)
    a.out.write_text(json.dumps(json_safe(report),indent=2),encoding='utf8');print(json.dumps(json_safe({k:v for k,v in report.items() if k not in ['worst','accepted_state_checks','regions','cell_maximum_normalized_yield_excess']})))


if __name__=='__main__':main()
