"""Independent limit-equilibrium screens and sensitivity checks."""
import copy
import json
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools" / "exssas"))
from exssas_ground import audit_geometry
from limit_equilibrium import search, sensitivity, slice_factor


@pytest.mark.parametrize("pressure", [0., 10.])
def test_slice_factor_matches_independent_one_slice_balance(pressure):
    # Direct force balance for a single rigid wedge on an inclined plane.
    angle, phi = np.radians([30., 20.])
    length = 2./np.cos(angle)
    normal = 100*np.cos(angle)-pressure*length
    expected = (8*length+normal*np.tan(phi))/(100*np.sin(angle))
    data = [dict(weight=100., width=2., angle=angle, cohesion=8., phi=20., water=pressure)]
    for method in ("bishop", "janbu"):
        result = slice_factor(data, method)
        assert result["factor"] == pytest.approx(expected, abs=1e-8)
        assert result["minimum_effective_normal_kN_m"] == pytest.approx(normal, abs=1e-7)
        assert result["residual"] < 1e-8


@pytest.mark.parametrize("bad", [
    [dict(weight=0., width=1., angle=0., cohesion=1., phi=20., water=0.)],
    [dict(weight=10., width=1., angle=np.pi/2, cohesion=1., phi=20., water=0.)],
    [dict(weight=10., width=1., angle=.2, cohesion=1., phi=20., water=20.)],
])
def test_slice_factor_rejects_nonphysical_slices(bad):
    with pytest.raises(ValueError):
        slice_factor(bad, "bishop")
    with pytest.raises(ValueError):
        slice_factor(bad, "janbu")


def slope_case():
    source = ROOT / "tools" / "exssas" / "slope_example.json"
    ground = json.loads(source.read_text(encoding="utf-8"))
    ground["audit"] = audit_geometry(ground)
    return ground


def test_circular_and_noncircular_search_record_admissible_and_rejected_trials():
    ground = slope_case()
    definition = json.loads((ROOT / "tools" / "exssas" / "search_example.json").read_text(encoding="utf-8"))
    result = search(ground, **definition)
    assert result["status"] == "SAMPLED_SURFACES"
    assert {"bishop", "janbu"} <= set(result["best_by_method"])
    assert result["accepted"]
    assert all(item["factor"] > 0 for item in result["accepted"])
    assert result["rejected"]
    assert all("reason" in item for item in result["rejected"])
    reversed_ground = copy.deepcopy(ground)
    reversed_ground["ground"] = list(reversed(reversed_ground["ground"]))
    with pytest.raises(ValueError, match="single-valued"):
        search(reversed_ground, **definition)


def test_water_and_never_cut_change_screen_without_claiming_global_failure():
    ground = slope_case()
    definition = dict(spacing=.25, paths=[[[0., 4.], [2., 2.7], [4., 1.5], [6., 1.], [8., 2.]]], circles=[])
    dry = copy.deepcopy(ground)
    dry["water"] = []
    dry["search"]["never_cut"] = []
    with_water = search(ground, **definition)
    ground["water"] = [[0., 2.], [8., 2.]]
    with_water = search(ground, **definition)
    without_water = search(dry, **definition)
    assert with_water["best_by_method"]["janbu"]["factor"] != pytest.approx(
        without_water["best_by_method"]["janbu"]["factor"])
    blocked = copy.deepcopy(dry)
    blocked["search"]["never_cut"] = [[3., 1.5, 4., 1.5]]
    rejected = search(blocked, **definition)
    assert rejected["status"] == "NO_ADMISSIBLE_SURFACE"
    assert any("excluded" in item["reason"] for item in rejected["rejected"])


def test_sensitivity_is_reproducible_and_budgeted():
    ground = slope_case()
    definition = dict(spacing=.3, circles=[], paths=[[[0., 4.], [2., 2.7], [4., 1.5], [6., 1.], [8., 2.]]])
    kwargs = dict(samples=6, seed=42, cohesion_scale=(.9, 1.1), phi_delta_deg=(-1., 1.), water_delta_m=(0., .02))
    first = sensitivity(ground, definition, **kwargs)
    second = sensitivity(ground, definition, **kwargs)
    assert first == second
    assert first["summary"]["janbu"]["admissible"] == 6
    with pytest.raises(ValueError, match="budget"):
        sensitivity(ground, dict(spacing=.3, circles=[], paths=[], path_families=[
            dict(x=[0., 2., 4., 6., 8.], y_options=[[4.], [2., 2.1, 2.2, 2.3], [1.5, 1.6, 1.7, 1.8], [1.], [2.]])
        ]), samples=1000, seed=1)


def test_reflection_reverses_rotation_but_preserves_both_factors():
    g = slope_case()
    mirror = copy.deepcopy(g)
    flip = lambda points: [[8-x, y] for x, y in points[::-1]]
    mirror["ground"] = flip(g["ground"])
    mirror["layers"][0]["polygon"] = flip(g["layers"][0]["polygon"])
    path = [[1, 4], [3, 2.8], [5, 1.85], [7, 2]]
    left = search(g, .2, circles=[[5, 6.5, 4.4]], paths=[path])
    right = search(mirror, .2, circles=[[3, 6.5, 4.4]], paths=[flip(path)])
    for method in ("bishop", "janbu"):
        assert left["best_by_method"][method]["factor"] == pytest.approx(
            right["best_by_method"][method]["factor"], rel=1e-9)


def _level_slope(start=None, rise=0.):
    top = [[0., 2.], [4., 2.+rise]]
    ground = dict(kh=0., gamma_water=10., ground=top, water=[],
                  loads=[] if start is None else [dict(active=True, x1=start, x2=start+1., q=10.)],
                  layers=[dict(id=1, polygon=[[0., -1.], [4., -1.], top[1], top[0], [0., -1.]],
                               cohesion=2., phi=20., gamma_t=18., gamma_sat=20.)])
    ground["audit"] = audit_geometry(ground)
    return ground


@pytest.mark.parametrize("rise", [0., 1e-12, -1e-12])
def test_equal_height_janbu_mirrors_drive_angles_and_reactions(rise):
    definition = dict(paths=[[[0., 2.], [2., 1.], [4., 2.]]])
    left = search(_level_slope(.5, rise), .5, **definition)
    right = search(_level_slope(2.5, rise), .5, **definition)
    assert left["status"] == right["status"] == "SAMPLED_SURFACES"
    a, b = [trial["best_by_method"]["janbu"] for trial in (left, right)]
    for best in (a, b):
        assert best["factor"] == pytest.approx(6.1641666574, abs=1e-8)
        assert best["minimum_effective_normal_kN_m"] == pytest.approx(1.1336, abs=5e-5)
        assert sum(row["weight"]*np.tan(row["angle"]) for row in best["slice_data"]) == pytest.approx(5.)
    np.testing.assert_allclose([r["angle"] for r in a["slice_data"]],
                               [r["angle"] for r in b["slice_data"][::-1]], atol=1e-11)


def test_level_bishop_reflection_and_zero_driving_rejection():
    circle = dict(circles=[[2., 3., np.sqrt(5.)]])
    a, b = [search(_level_slope(x), .5, **circle)["best_by_method"]["bishop"] for x in (.5, 2.5)]
    for key in ("factor", "minimum_effective_normal_kN_m"):
        assert a[key] == pytest.approx(b[key], rel=1e-10)
    result = search(_level_slope(), .5, paths=[[[0., 2.], [2., 1.], [4., 2.]]], **circle)
    assert result["status"] == "NO_ADMISSIBLE_SURFACE"
    assert len(result["rejected"]) == 2
    assert all("Nonpositive gravitational" in r["reason"] for r in result["rejected"])
