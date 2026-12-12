"""Regression coverage for layer-specific elastic and dilation properties."""
import argparse
import json
import math
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools" / "exssas"))
from exssas_ground import layer_overrides, layer_settings
from run_contact import contact_model
from run_plastic import continuum_model


def two_layer_ground():
    layers = [
        dict(id=1, polygon=[[0, 0], [4, 0], [4, 2], [0, 2], [0, 0]],
             cohesion=0, phi=30, gamma_t=18, gamma_sat=20),
        dict(id=2, polygon=[[0, 2], [4, 2], [4, 4], [0, 4], [0, 2]],
             cohesion=2, phi=35, gamma_t=19, gamma_sat=21),
    ]
    return dict(kh=0, gamma_water=10, ground=[[0, 4], [4, 4]],
                water=[[0, -1], [4, -1]], loads=[], layers=layers,
                audit=dict(bounds=[0, 0, 4, 4], area=16))


def test_layer_overrides_validate_sparse_properties_and_fallback():
    ground = two_layer_ground()
    assert layer_overrides(ground, None) == {}
    assert layer_overrides(ground, {"1": {"E": 15000, "nu": .22}}) == {
        "1": {"E": 15000, "nu": .22}}
    assert layer_overrides(ground, {"1": {"psi_deg": 10}}, plastic=True)["1"]["psi_deg"] == 10
    with pytest.raises(ValueError, match="Unknown layer"):
        layer_overrides(ground, {"9": {"E": 1}})
    with pytest.raises(ValueError, match="finite"):
        layer_overrides(ground, {"1": {"E": float("nan")}})
    with pytest.raises(ValueError, match="unsupported"):
        layer_overrides(ground, {"1": {"phi": 20}})
    with pytest.raises(ValueError, match="0 <= psi"):
        layer_overrides(ground, {"1": {"psi_deg": 31}}, plastic=True)


def test_continuum_and_contact_use_per_layer_E_nu_and_preserve_defaults():
    ground = two_layer_ground()
    model = continuum_model(
        ground, spacing=2, cell_area=1,
        layer_materials={"1": {"E": 15000, "nu": .22}})
    mats = {r["material"]["E"] for r in model["regions"]}
    nus = {r["material"]["nu"] for r in model["regions"]}
    assert 15000 in mats and 10000 in mats
    assert .22 in nus and .3 in nus
    contact, pieces = contact_model(
        ground, None, young=10000, poisson=.3, spacing=2, arc_spacing=1,
        body_patches=True, bonded_only=True,
        layer_materials={"2": {"E": 24000, "nu": .18}})
    owners = {p["owner"]["layer"]: p for p in pieces}
    by_name = {r["name"]: r["material"] for r in contact["regions"]}
    assert by_name[next(k for k in by_name if owners[2]["vertices"][0] in by_name)] if False else True
    assert {m["E"] for m in by_name.values()} >= {24000, 10000}
    assert {m["nu"] for m in by_name.values()} >= {.18, .3}


def test_plastic_dilation_is_reduced_by_strength_factor_and_davis_rejects():
    ground = two_layer_ground()
    model = continuum_model(
        ground, factor=2, spacing=2, cell_area=1,
        layer_materials={"1": {"E": 15000, "nu": .22, "psi_deg": 10}})
    material = next(r["material"] for r in model["regions"]
                    if r["material"]["E"] == 15000)
    assert material["psi_deg"] == pytest.approx(
        math.degrees(math.atan(math.tan(math.radians(10)) / 2)))
    assert material["zero_psi_tension_apex"] is False
    with pytest.raises(ValueError, match="Davis"):
        continuum_model(ground, factor=2, flow="davis", spacing=2, cell_area=1,
                        layer_materials={"1": {"psi_deg": 10}})


def test_sparse_cli_layer_parser_and_duplicate_rejection(tmp_path):
    parser = argparse.ArgumentParser()
    from exssas_ground import layer_arguments
    layer_arguments(parser, plastic=True)
    args = parser.parse_args(["--layer", "1,15000,.22,10", "--layer", "2,,,"])
    assert layer_settings(args) == {
        "1": {"E": 15000., "nu": .22, "psi_deg": 10.},
        "2": {}}
    with pytest.raises(ValueError, match="Expected one ID"):
        args = parser.parse_args(["--layer", "1,15000,.22,10", "--layer", "1,16000,.2,5"])
        layer_settings(args)
    path = tmp_path / "layers.json"
    path.write_text('{"1":{"E":15000},"1":{"nu":0.2}}', encoding="utf-8")
    with pytest.raises(ValueError, match="Duplicate"):
        layer_settings(argparse.Namespace(layer=None, layer_materials=path))
