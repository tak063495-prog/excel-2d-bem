"""Strength reduction of a planar mechanism and the V1 slope cuts."""
import json

import numpy as np
from threadpoolctl import threadpool_limits

from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.srm import continue_strength
from run_v1 import HERE, MANIFEST, write_json
from test_contact import LAW, block_model


def manufactured():
    driving = 4.
    model, sigma_n = block_model(0, driving)
    upper = model["regions"][0]
    upper["boundary_conditions"][1]["type"] = list("tt")
    upper["boundary_conditions"][1]["values"] = [driving, sigma_n]
    # Uniform fields solve the pre-limit branch. At larger F, integration
    # of the interface law gives a maximum resisting force below the applied
    # horizontal resultant. Rigid horizontal translation is admissible.
    limit = LAW.strength(-sigma_n) / driving
    factors = [1., limit-.004, limit, limit+.004]
    problem = ClosedInterface(model)
    history = continue_strength(problem, LAW, factors)
    if (len(history) != 4 or not all(trial.accepted for trial in history[:3])
            or history[-1].accepted):
        raise AssertionError([trial.diagnostics() for trial in history])
    upper_factor = history[-1].factor
    excess = 2 * (driving - LAW.reduced(upper_factor).strength(-sigma_n))
    if not excess > 0:
        raise AssertionError("The upper factor does not have a force-infeasibility certificate.")
    print(f"Straight block: analytic F={limit:g}, admissible translation, upper-trial excess force={excess:g}", flush=True)
    return dict(input_model=model, theoretical_F=limit, certified_for_discrete_block_F=limit,
                lower_upper_factors=[history[-2].factor, upper_factor],
                upper_trial_force_excess_kN_m=excess, status="PASS",
                path=[trial.diagnostics() for trial in history])


def slope_inputs(index, spacing, line):
    material = {key: MANIFEST["material"][key] for key in ("E", "nu", "gamma")}
    model = cut_model(MANIFEST["vertices"], [(edge["type"], edge["values"])
                                             for edge in MANIFEST["edges"]], line, material, spacing)
    case = MANIFEST["cases"][index]
    return model, Coulomb(case["c"], np.tan(np.deg2rad(case["phi_deg"])))


def run():
    experiment = manufactured()
    cases = []
    source = json.loads((HERE / "v1.json").read_text())[0]
    for index, case in enumerate(source["cases"]):
        model, law = slope_inputs(index, 1., case["line_m"])
        initial = MANIFEST["proposed_search"]["initial_stable_F"][index]
        factors = np.linspace(initial, max(initial+.1, case["ratio"] * 1.1), 8)
        history = continue_strength(ClosedInterface(model), law, factors)
        print(f"{case['id']}: accepted {sum(trial.accepted for trial in history)}/{len(history)}, "
              f"last factor={history[-1].factor:.6f}, "
              f"minimum pressure={np.min(history[-1].result.compression):.4f} kPa", flush=True)
        cases.append(dict(id=case["id"], input_model=model, continuation_schedule=factors,
                          fixed_line_m=case["line_m"], source_search_ratio=case["ratio"], Fs=None,
                          status="UNDETERMINED", path=[trial.diagnostics() for trial in history]))
    write_json("v4.json", dict(straight_block=experiment, slopes=cases))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        run()
