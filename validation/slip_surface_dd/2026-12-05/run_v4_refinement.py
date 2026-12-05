"""Hold the cut and strength fixed while refining its boundary panels."""
import json

from threadpoolctl import threadpool_limits

from elasticbem.slip_surface_dd.contact import ClosedInterface
from elasticbem.slip_surface_dd.srm import continue_strength
from run_v1 import HERE, write_json
from run_v4 import slope_inputs


def run():
    case = json.loads((HERE / "v4.json").read_text())["slopes"][2]
    # Case 3 has contact slip in the first trial and the smallest measured force
    # departure from the phase gate. Keep geometry, material and factor fixed.
    factor = case["continuation_schedule"][0]
    results = [dict(panel_spacing_m=1, measurements=case["path"][0])]
    for spacing in (.5, .25):
        model, law = slope_inputs(2, spacing, case["fixed_line_m"])
        trial, = continue_strength(ClosedInterface(model), law, [factor])
        result = trial.diagnostics()
        force = max(row["relative_error"] for row in result["force"])
        print(f"Case3 h={spacing:g} m, F={factor:g}, max force residual={force:.6g}, "
              f"accepted={trial.accepted}, sliding={result['sliding_nodes']}", flush=True)
        results.append(dict(panel_spacing_m=spacing, input_model=model, measurements=result))
    write_json("v4-refinement.json", dict(id=case["id"], line_m=case["fixed_line_m"], trials=results))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        run()
