"""Independent flow, flux, patch-transfer and elastic column regressions."""
import copy
import json
from pathlib import Path
import sys

import numpy as np
import pytest
from elasticbem.seepage import couple_seepage
from elasticbem.slip_surface_dd.geometry import polygon_region

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools/exssas"))
from run_seepage import run


def soil(name, points, bc=None):
    if bc is None:
        bc = [(["u", "u"], [0, 0])] * len(points)
    return polygon_region(name, points, bc, {"E": 10000., "nu": .3}, spacing=1.)[0]


def rectangular():
    v = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]]
    bc = [(["t", "u"], [0, 0]), (["u", "t"], [0, 0]),
          (["t", "t"], [0, 0]), (["u", "t"], [0, 0])]
    return dict(dimension=2, state="plane_strain", element_order=2, solver={"backend": "dense"},
                regions=[soil("block", v, bc)])


def settings():
    return dict(materials={"block": dict(conductivity_m_s=2e-5, gamma_total_kN_m3=20.)},
                gamma_water_kN_m3=10., max_area_m2=.08,
                prescribed_heads=[dict(segment=[[0, 0], [0, 1]], head=2.),
                                  dict(segment=[[1, 0], [1, 1]], head=1.)])


def test_steady_gradient_and_discharge_on_unit_square():
    model = rectangular()
    orig = copy.deepcopy(model)
    coupled, flow = couple_seepage(model, settings())
    assert orig == model and "body_patches" not in model["regions"][0]
    x, y = np.asarray(flow["vertices_m"]).T
    np.testing.assert_allclose(flow["head_m"], 2 - x, atol=1e-11)
    np.testing.assert_allclose(flow["pressure_kPa"], 10 * (2 - x - y), atol=1e-10)
    np.testing.assert_allclose(np.array(flow["darcy_flux_m_s"]) - [2e-5, 0], 0, atol=1e-14)
    assert flow["balance"]["inflow_m2_s"] == pytest.approx(2e-5)
    assert flow["balance"]["outflow_m2_s"] == pytest.approx(2e-5)
    for patch in coupled["regions"][0]["body_patches"]:
        np.testing.assert_allclose(patch["pressure"], [20., -10., -10.], atol=1e-9)


def test_two_permeabilities_in_series_and_concave_terrain():
    m = rectangular()
    m["regions"].append(soil("right", [[1, 0], [2, 0], [2, 1], [1, 1]]))
    f = settings()
    f["materials"]["right"] = dict(conductivity_m_s=1e-5, gamma_total_kN_m3=19.)
    f["prescribed_heads"][1]["segment"] = [[2, 0], [2, 1]]
    with pytest.raises(ValueError, match="mechanical bonding"):
        couple_seepage(m, f)
    m["interfaces"] = [dict(region_a="block", region_b="right", elements_a=[1], elements_b=[3])]
    with pytest.raises(ValueError, match="externally prescribed"):
        couple_seepage(m, f)
    del m["regions"][0]["boundary_conditions"][1]
    del m["regions"][1]["boundary_conditions"][3]
    _, flow = couple_seepage(m, f)
    x = np.asarray(flow["vertices_m"])[:, 0]
    expected = np.where(x <= 1, 2 - x / 3, 1 + (2 - x) * 2 / 3)
    np.testing.assert_allclose(flow["head_m"], expected, atol=1e-10)
    np.testing.assert_allclose(np.asarray(flow["darcy_flux_m_s"]) - [2e-5/3, 0], 0, atol=1e-12)
    assert set(flow["region"]) == {"block", "right"}
    m["interfaces"] = []
    m["regions"] = [soil("block", [[0, 0], [2, 0], [2, 1], [1, 1], [1, 2], [0, 2]])]
    f = settings()
    f["prescribed_heads"] = [dict(segment=[[0, 0], [0, 2]], head=2.)]
    _, flow = couple_seepage(m, f)
    np.testing.assert_allclose(flow["head_m"], 2, atol=1e-10)
    triangles = np.array(flow["vertices_m"])[flow["triangles"]]
    assert not np.any(np.all(triangles.mean(axis=1) > 1, axis=1))


def test_hydrostatic_effective_stress_and_body_resultant_via_export(tmp_path):
    m = rectangular()
    m["regions"][0]["interior_points"] = [[.45, .6]]
    f = settings()
    f["prescribed_heads"] = [dict(segment=[[0, 1], [1, 1]], head=1.)]
    f["max_area_m2"] = .5
    src, bc, out = tmp_path / "model.json", tmp_path / "flow.json", tmp_path / "out"
    src.write_text(json.dumps(m), encoding="utf-8")
    bc.write_text(json.dumps(f), encoding="utf-8")
    assert run(src, bc, out) == 0
    report = json.loads((out / "report.json").read_text(encoding="utf-8"))
    assert report["all_requested_checks_passed"]
    flow = json.loads((out / "seepage.json").read_text(encoding="utf-8"))
    vtk = (out / "seepage.vtk").read_text(encoding="ascii").splitlines()
    n, m = len(flow["vertices_m"]), len(flow["triangles"])
    a = vtk.index(f"CELLS {m} {4*m}") + 1
    assert [list(map(int, row.split())) for row in vtk[a:a+m]] == [
        [3, *tri] for tri in flow["triangles"]]
    assert f"POINT_DATA {n}" in vtk and f"CELL_DATA {m}" in vtk
    for name in ("head_m", "pressure_kPa"):
        a = vtk.index(f"SCALARS {name} double 1") + 2
        np.testing.assert_allclose(np.asarray(vtk[a:a+n], float), flow[name])
    a = vtk.index("VECTORS darcy_flux_m_s double") + 1
    np.testing.assert_allclose(np.asarray([row.split() for row in vtk[a:]], float),
                               np.zeros((m, 3)), atol=1e-14)
    region = report["regions"][0]
    np.testing.assert_allclose(region["resultant_body_force_kN"], [0, -10], atol=1e-9)
    np.testing.assert_allclose(region["equilibrium_imbalance_kN"], 0, atol=1e-5)
    assert region["interior_reports"][0]["stress_convention"] == "effective"
    with np.load(out / "solution.npz", allow_pickle=False) as data:
        sigma = data["region_0_interior_stress"][0]
        np.testing.assert_allclose(sigma[1, 1], -4., atol=1e-4)
        np.testing.assert_allclose(sigma[0, 0], -4. * .3 / .7, atol=1e-4)
    with pytest.raises(FileExistsError):
        run(src, bc, out)


def test_conflicts_negative_pressures_missing_heads_and_budget():
    m, f = rectangular(), settings()
    for case, text in [("conductivity", "conductivity"), ("budget", "budget"),
                       ("negative", "Negative pore pressure"), ("outside", "exterior"),
                       ("clash", "Conflicting"), ("empty", "head")]:
        bad = copy.deepcopy(f)
        if case == "conductivity":
            bad["materials"]["block"]["conductivity_m_s"] = 0.
        elif case == "budget":
            bad["max_triangles"] = 2
        elif case == "negative":
            bad["prescribed_heads"][0]["head"] = 0.
        elif case == "outside":
            bad["prescribed_heads"][0]["segment"] = [[.5, 0], [.5, 1]]
        elif case == "clash":
            bad["prescribed_heads"].append(dict(segment=[[0, 1], [1, 1]], head=3.))
        elif case == "empty":
            bad["prescribed_heads"] = []
        with pytest.raises(ValueError, match=text):
            couple_seepage(m, bad)
    m["regions"][0]["material"]["gamma"] = 20
    with pytest.raises(ValueError, match="competing"):
        couple_seepage(m, f)


def test_linear_head_trace_and_no_silent_disconnected_or_point_only_flow():
    m = rectangular()
    f = settings()
    f["prescribed_heads"] += [dict(segment=[[0, y], [1, y]], head=[2., 1.]) for y in [0., 1.]]
    _, field = couple_seepage(m, f)
    np.testing.assert_allclose(field["head_m"], 2 - np.asarray(field["vertices_m"])[:, 0], atol=1e-10)
    f["materials"]["island"] = dict(conductivity_m_s=1e-6, gamma_total_kN_m3=20.)
    m["regions"].append(soil("island", [[2, 0], [3, 0], [3, 1], [2, 1]]))
    with pytest.raises(ValueError, match="every connected"):
        couple_seepage(m, f)
    m["regions"][1] = soil("island", [[1, 1], [2, 1], [2, 2], [1, 2]])
    with pytest.raises(ValueError, match="Point-only"):
        couple_seepage(m, f)
    m["regions"][1] = soil("island", [[.5, 0], [1.5, 0], [1.5, 1], [.5, 1]])
    with pytest.raises(ValueError, match="overlap"):
        couple_seepage(m, f)


def test_partial_mechanical_tie_does_not_join_an_entire_hydraulic_face():
    m = rectangular()
    bc = [(["u", "u"], [0., 0.])] * 4
    m["regions"] = [
        soil("block", [[0, 0], [1, 0], [1, 2], [0, 2]], [bc[0], None, bc[2], bc[3]]),
        soil("right", [[1, 0], [2, 0], [2, 2], [1, 2]], [bc[0], bc[1], bc[2], None])]
    m["interfaces"] = [dict(region_a="block", region_b="right", elements_a=[1], elements_b=[5])]
    f = settings()
    f["materials"]["right"] = dict(conductivity_m_s=1e-6, gamma_total_kN_m3=20.)
    with pytest.raises(ValueError, match="full mechanical"):
        couple_seepage(m, f)

def test_step_down_and_recovery_with_storage_and_final_bem_transfer():
    from elasticbem.seepage import transient_seepage
    flow = settings()
    flow["materials"]["block"]["specific_storage_per_m"] = .01
    flow["prescribed_heads"][1]["head"] = 2.
    flow["history"] = [dict(time_s=5, heads=[1.2, 2.]), dict(time_s=50),
                       dict(time_s=100, heads=[2., 2.]), dict(time_s=1.e12)]
    base = rectangular()
    coupled, report = transient_seepage(base, flow)
    initial, down, later, up, final = report["steps"]
    np.testing.assert_allclose(initial["head_m"], 2., atol=1e-10)
    assert np.mean(later["head_m"]) < np.mean(down["head_m"]) < 2.
    assert np.mean(up["head_m"]) > np.mean(later["head_m"])
    assert down["balance"]["storage_rate_m2_s"] < 0
    assert up["balance"]["storage_rate_m2_s"] > 0
    for step in report["steps"][1:]:
        b = step["balance"]
        assert abs(b["inflow_m2_s"]-b["outflow_m2_s"]-b["storage_rate_m2_s"]) < 1e-12
    np.testing.assert_allclose(final["head_m"], 2., atol=1e-8)
    assert "body_patches" not in base["regions"][0]
    for patch in coupled["regions"][0]["body_patches"]:
        np.testing.assert_allclose(patch["pressure"], [20, 0, -10], atol=1e-7)


def test_transient_boundary_and_data_errors_are_not_silently_accepted():
    from elasticbem.seepage import transient_seepage
    flow = settings()
    flow["history"] = [dict(time_s=1)]
    with pytest.raises(ValueError, match="specific storage"):
        transient_seepage(rectangular(), flow)
    flow["materials"]["block"]["specific_storage_per_m"] = .01
    for data, pattern in (([dict(time_s=2, heads=[.1, 2])], "Negative pore"),
                          ([dict(time_s=1), dict(time_s=1)], "increasing"),
                          ([dict(time_s=10, heads=[1.])], "segment")):
        flow["history"] = data
        with pytest.raises(ValueError, match=pattern):
            transient_seepage(rectangular(), flow)
