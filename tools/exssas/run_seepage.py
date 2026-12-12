"""Solve steady or transient saturated 2D seepage and run the effective-stress elastic BEM."""
import argparse
import json
from pathlib import Path
from elasticbem.io import save
from elasticbem.seepage import couple_seepage, transient_seepage


def write_flow_vtk(path, field):
    """Legacy ASCII triangular grid with nodal heads and element-wise Darcy flux."""
    xy, cells = field["vertices_m"], field["triangles"]
    with path.open("w", encoding="ascii", newline="\n") as stream:
        stream.write("# vtk DataFile Version 3.0\nSaturated seepage (XY in m)\n"
                     "ASCII\nDATASET UNSTRUCTURED_GRID\n")
        stream.write(f"POINTS {len(xy)} double\n")
        for x, y in xy:
            stream.write(f"{x:.17g} {y:.17g} 0\n")
        stream.write(f"CELLS {len(cells)} {4 * len(cells)}\n")
        for i, j, k in cells:
            stream.write(f"3 {i} {j} {k}\n")
        stream.write(f"CELL_TYPES {len(cells)}\n" + "5\n" * len(cells))
        stream.write(f"POINT_DATA {len(xy)}\n")
        for name in ("head_m", "pressure_kPa"):
            stream.write(f"SCALARS {name} double 1\nLOOKUP_TABLE default\n")
            for value in field[name]:
                stream.write(f"{value:.17g}\n")
        stream.write(f"CELL_DATA {len(cells)}\nVECTORS darcy_flux_m_s double\n")
        for qx, qy in field["darcy_flux_m_s"]:
            stream.write(f"{qx:.17g} {qy:.17g} 0\n")


def run(model_path, flow_path, out):
    model = json.loads(model_path.read_text(encoding="utf-8-sig"))
    flow = json.loads(flow_path.read_text(encoding="utf-8-sig"))
    if out.exists():
        raise FileExistsError(out)
    solve = transient_seepage if "history" in flow else couple_seepage
    coupled, report = solve(model, flow)
    out.mkdir(parents=True, exist_ok=False)
    for filename, payload in [("model.json", coupled), ("seepage.json", report)]:
        (out / filename).write_text(json.dumps(payload, indent=2, ensure_ascii=False,
                                               allow_nan=False) + "\n", encoding="utf-8")
    write_flow_vtk(out / "seepage.vtk", report)
    return save(coupled, out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path, help="BEM model.json with effective exterior tractions")
    parser.add_argument("hydraulics", type=Path, help="Material and head conditions as JSON")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    args = parser.parse_args()
    raise SystemExit(run(args.model, args.hydraulics, args.out))
