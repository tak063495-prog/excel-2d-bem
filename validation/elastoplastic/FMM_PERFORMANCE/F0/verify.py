"""Run the relevant existing regressions outside their tracked output folders."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np


def bonded_scatter():
    from elasticbem.fmm_elastoplastic import FMMElastoplasticProblem
    from elasticbem.interior_maps import BoundaryStrainMap
    from verify_fmm_coupling import fmm_model
    from verify_fmm_elastoplastic import fixed_model

    problem = FMMElastoplasticProblem(fmm_model(fixed_model(1, .2)))
    maps = []
    for k, (region, ids) in enumerate(zip(problem.regions, problem.region_cells)):
        if ids:
            rows = (np.asarray(ids)[:, None]*problem.ke+np.arange(problem.ke)).ravel()
            mapping = BoundaryStrainMap(problem._cell_points(ids), region["mesh"], region["mat"],
                                        u_scale=problem.length, t_scale=region["mat"].E, stress_tol=1e-7)
            maps.append((k, rows, mapping))
    reference = np.zeros_like(problem.L)
    for column in range(problem.n):
        vector = np.zeros(problem.n)
        vector[column] = problem.length
        u, t = problem.decode(vector)
        for k, rows, mapping in maps:
            reference[rows, column] = mapping.apply(u[k], t[k])
    np.testing.assert_array_equal(problem.L, reference)
    return dict(status="PASS", map_shape=problem.L.shape, bonded_nodes=len(problem.pairs))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("suite", choices=("source", "2d", "3d", "boundary", "reduced", "bonded"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]/"source/elastic_bem_unified"))
    if args.suite == "bonded":
        output.mkdir(parents=True, exist_ok=True)
        (output/"report.json").write_text(json.dumps(bonded_scatter(), indent=2)+"\n")
        return 0
    sys.argv = [sys.argv[0]] + {"3d": ["--3d"], "reduced": ["--quick"]}.get(args.suite, [])
    if args.suite in ("2d", "3d"):
        import verify_fmm_coupling as suite
    elif args.suite == "source":
        import verify_source_fmm as suite
    elif args.suite == "boundary":
        import verify_boundary_actions as suite
    else:
        import verify_elastic_elimination as suite
    suite.OUT = output
    return suite.main()


if __name__ == "__main__":
    raise SystemExit(main())
