"""Shared helpers for the FMM experiments (read-only use of the T-9 candidate file f/f-candidates-all.json)."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "g"), os.path.join(HERE, "..", "d"), os.path.join(HERE, "..", "f"), os.path.join(HERE, "..")]
from elasticbem.slip_surface_dd.geometry import cut_model  # noqa: E402
from make_candidates_all import line_of  # noqa: E402
from run_c2_verify_opening import MATERIAL, CONDITIONS  # noqa: E402
from run_v1 import MANIFEST  # noqa: E402


def model_for(gid, chord, spacing, end_spacing=.0625, grading=.5):
    geo = next(g for g in json.load(open(os.path.join(HERE, "..", "f", "f-candidates-all.json")))["geometries"] if g["gid"] == gid)
    return cut_model(MANIFEST["vertices"], CONDITIONS, line_of(geo, float(chord)), MATERIAL, float(spacing),
                     end_spacing=end_spacing, grading=grading)
