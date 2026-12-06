"""Try surface updates under redistributed stresses, including failed force gates."""
import json

import numpy as np
from threadpoolctl import threadpool_limits

from elasticbem.slip_surface_dd.contact import Coulomb
from elasticbem.slip_surface_dd.geometry import surface_graph
from elasticbem.slip_surface_dd.iteration import iterate_surface
from run_v1 import CONFIG, HERE, MANIFEST, draw, write_json
from run_v4 import slope_inputs


def run():
    source = json.loads((HERE / "v1.json").read_text())[0]
    fixed = json.loads((HERE / "v4.json").read_text())["slopes"]
    ground = CONFIG["slope_ground_m"]
    graph = surface_graph(ground, source["search_spacing_m"], CONFIG["entry_x_m"],
                          CONFIG["exit_x_m"], max_slope=CONFIG["max_path_slope"])
    lookup = {tuple(point): i for i, point in enumerate(graph.points)}
    results, figures = [], []
    for index, (case, fixed_case) in enumerate(zip(source["cases"], fixed)):
        prior = fixed_case["path"][0]
        material = MANIFEST["cases"][index]
        law = Coulomb(material["c"], np.tan(np.deg2rad(material["phi_deg"])))
        shear, normal = np.abs(prior["shear_kPa"]), np.asarray(prior["compression_kPa"])
        significant = shear > 1e-8
        onset = float(np.min(law.strength(normal[significant]) / shear[significant]))
        factor = max(prior["factor"], 1.05 * onset)
        nodes = [lookup[tuple(point)] for point in case["line_m"]]
        def build(line):
            return slope_inputs(index, 1., line)[0]
        status, history = iterate_surface(graph, nodes, ground, build, law, factor,
                                          guard=.05, max_iterations=3, exploratory=True)
        print(f"{case['id']}: F={factor:.6f}, {status}, steps={len(history)}, "
              f"sliding={[item['sliding_nodes'] for item in history]}", flush=True)
        results.append(dict(id=case["id"], factor=factor, approximate_local_slip_onset=onset,
                            status=status, history=history))
        end = history[-1]
        figures.append((case["id"], end.get("new_line_m", end["line_m"])))
    draw("v5-redistributed-lines.svg", MANIFEST["vertices"], figures)
    write_json("v5.json", results)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        run()
