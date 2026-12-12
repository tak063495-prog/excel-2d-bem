"""Run an explicitly selected analysis for the optional Excel workbook."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import traceback

os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "source" / "elastic_bem_unified"))
TOOLS = Path(__file__).resolve().parent
DEFAULTS = {key: TOOLS / f"{key}_example.json"
            for key in ("ground", "footing", "plate", "biot", "transient", "unconfined")}
DEFAULTS.update(stability=TOOLS / "search_example.json", structure=TOOLS / "loads_example.json")
MODELS = {key: ROOT / "outputs/bem_vba_stage3/example/model.json"
          for key in ("transient", "structure")}
MODELS["stability"] = TOOLS / "slope_example.json"


def _load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def _clean(value):
    if isinstance(value, (float, int)):
        if not math.isfinite(value):
            raise ValueError("Non-finite metric")
        return str(value)
    text = " ".join(str(value).split())[:350]
    return "'" + text if text.startswith(("=", "+", "-", "@")) else text


def _write(path, rows):
    temporary = path.with_suffix(".tmp")
    text = "".join("\t".join(map(_clean, row)) + "\n" for row in rows)
    temporary.write_text(text, encoding="utf-16")
    temporary.replace(path)


def _snapshot(source, out):
    if source.suffix.lower() != ".json":
        raise ValueError("Select a JSON file")
    raw = source.read_bytes()
    out.write_bytes(raw)
    return hashlib.sha256(raw).hexdigest()


def execute(kind, source, model, out):
    data = _load(source)
    if kind == "structure":
        from elasticbem.structure import analyze
        return analyze(_load(model), **data)
    if kind in ("footing", "plate"):
        from run_interaction import run
        expected = ("bem_footing", "compare") if kind == "footing" else ("shell",)
        if data.get("analysis", "bem_footing") not in expected:
            raise ValueError("Expected " + " or ".join(expected))
        return run(data)
    if kind == "ground":
        from run_ground import run, write_outputs
        result = run(data)
        write_outputs(result, out / "ground")
        return result
    if kind in ("biot", "unconfined"):
        from run_water import export
        if data["analysis"] != kind:
            raise ValueError(f"Expected {kind}")
        return export(data, out / "water")
    if kind == "transient":
        from run_seepage import run
        if not data.get("history"):
            raise ValueError("Transient analysis requires history")
        directory = out / "seepage"
        code = run(model, source, directory)
        report = _load(directory / "seepage.json")
        report["mechanical"] = _load(directory / "report.json")
        if code or not report["mechanical"]["all_requested_checks_passed"]:
            raise ValueError("Mechanical solve did not pass. Inspect seepage/report.json")
        return report
    if kind == "stability":
        from run_stability import load_ground, run
        return run(load_ground(model), data)
    raise ValueError("Unknown analysis")


def describe(kind, data):
    """The chart is a sampled view. The full numerical output stays in result.json."""
    metrics = []
    plot = []

    def add(name, value, unit=""):
        metrics.append((name, value, unit))

    def series(xlabel, ylabel, points):
        points = list(points)
        if points:
            stride = max(1, math.ceil((len(points) - 1) / 200))
            plot.append((xlabel, ylabel))
            plot.extend(points[:-1:stride])
            plot.append(points[-1])

    if kind == "structure":
        if not data or not all(case["solver"]["converged"] for case in data.values()):
            raise ValueError("One or more load cases did not converge")
        maximum = [max(math.hypot(*u) for region in case["regions"].values()
                       for u in region["u_m"]) * 1000 for case in data.values()]
        add("荷重ケース数", len(data))
        add("境界最大変位量", max(maximum), "mm")
        add("最大の相対残差", max(case["solver"]["true_relative_residual"] for case in data.values()))
        for i, name in enumerate(list(data)[:10]):
            add(f"{i + 1}  {name}  最大変位量", maximum[i], "mm")
        series("ケース番号", "境界最大変位量 [mm]", enumerate(maximum, 1))
    elif kind == "ground":
        stages = data["stages"]
        add("地層数", len(data["layers"]))
        add("施工段階数", len(stages))
        add("最終地表変位", 1000 * stages[-1]["surface_movement_m"], "mm")
        add("引張警告のある段階数", sum(bool(step["tension_warning"]) for step in stages))
        if "footing" in data:
            block = data["footing"]
            add("別計算の帯荷重", block["applied_kN_per_m"], "kN/m")
            add("帯荷重の鉛直反力", block["reaction_kN_per_m"], "kN/m")
            add("反力の相対誤差", block["normalized_imbalance"])
            add("帯荷重の最大沈下量", 1000 * max(block["settlement_m"]), "mm")
        series("施工段階", "地表変位 [mm]", ((i, 1000 * step["surface_movement_m"])
                                           for i, step in enumerate(stages)))
    elif kind == "footing":
        result = data["result"]
        solid = result.get("solid", result)
        solver = solid["solver"]
        if not solver["converged"]:
            raise ValueError("BEM interface did not converge")
        add("構造体・地盤", solid["method"])
        add("接触条件", solid["interface"])
        add("境界自由度", solid["boundary_dof"])
        add("鉛直荷重", solid["applied_kN_per_m"], "kN/m")
        add("鉛直反力", solid["reaction_kN_per_m"], "kN/m")
        add("反力の相対誤差", solid["normalized_imbalance"])
        add("最大の選点残差（補正前）", max(item["raw_collocation_relative"]
                                        for item in solver["equilibrium_compatibility"]) * 100, "%")
        add("BEM 基礎の平均沈下", solid["mean_settlement_m"] * 1000, "mm")
        add("BEM 基礎の不同沈下", solid["differential_m"] * 1000, "mm")
        add("接着面の引張警告", "あり" if solid["bonded_tension_warning"] else "なし")
        if "frame" in result:
            add("梁モデルの平均沈下", result["frame_mean_settlement_m"] * 1000, "mm")
            add("梁と BEM の平均沈下差", result["difference_frame_minus_solid_m"] * 1000, "mm")
        base = solid["base"]
        series("底面 X [m]", "BEM 基礎の沈下 [mm]",
               sorted((x, 1000 * v) for x, v in zip(base["x_m"], base["settlement_m"])))
    elif kind == "plate":
        result = data["result"]
        nodes = result["displacements_m_rad"]
        add("シェルの節点数", len(nodes))
        if result["solid"]:
            add("地盤の境界自由度", result["solid"]["bem_dof"])
            add("単位荷重の最大残差", result["solid"]["max_unit_residual"])
            add("相反性のずれ", result["solid"]["reciprocity_defect"])
        add("最大鉛直変位の絶対値", max(abs(d[2]) for d in nodes) * 1000, "mm")
        add("つり合い誤差", result["equilibrium_error"])
        add("変位適合の誤差", result["compatibility_error_m"], "m")
        series("節点番号", "鉛直変位 [mm]", ((i, 1000 * d[2]) for i, d in enumerate(nodes, 1)))
    elif kind == "stability":
        add("探索の判定", data["status"])
        add("有効な試行数", len(data["accepted"]))
        add("棄却した試行数", len(data["rejected"]))
        for method, best in data["best_by_method"].items():
            add(method.title() + " の最小値", best["factor"])
        add("適用範囲", "探索した面に限定")
        add("BEM 全体安全率", "この画面では未評価")
        series("有効試行番号", "試行面の安全率",
               ((i, case["factor"]) for i, case in enumerate(data["accepted"], 1)))
    else:
        steps = data["steps"]
        last = steps[-1]
        add("出力した時刻数", len(steps))
        add("最終時刻", last["time_s"], "s")
        if kind == "biot":
            add("境界自由度", data["diagnostics"]["boundary_dof"])
            add("最終の最大過剰間隙水圧", max(last["excess_kPa"]), "kPa")
            add("最終の地表最大沈下", max(last["surface_settlement_m"]) * 1000, "mm")
            add("累積収支誤差", last["cumulative_balance_error_m2"], "m²")
            series("時間 [s]", "地表最大沈下 [mm]",
                   ((step["time_s"], 1000 * max(step["surface_settlement_m"])) for step in steps))
        else:
            add("最終の最低水頭", min(last["head_m"]), "m")
            add("最終の最高水頭", max(last["head_m"]), "m")
            if kind == "transient":
                add("最大動水勾配", last["max_gradient"])
                add("最終の収支誤差", last["balance"]["balance_error_m2_s"], "m²/s")
                add("弾性 BEM の相対残差", data["mechanical"]["linear_solver"]["true_relative_residual"])
            else:
                add("全体収支誤差", last["global_balance_error_m2"], "m²")
            series("時間 [s]", "最低水頭 [m]",
                   ((step["time_s"], min(step["head_m"])) for step in steps))
    return metrics, plot


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", choices=sorted(DEFAULTS))
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--model", type=Path)
    args = parser.parse_args(argv)
    out, kind = args.out, args.analysis
    out.mkdir(parents=True, exist_ok=False)
    try:
        if args.model and kind not in MODELS:
            raise ValueError("A second JSON is not used for this analysis")
        source = out / "input.json"
        model = None
        hashes = [_snapshot(args.input or DEFAULTS[kind], source)]
        if kind in MODELS:
            model = out / "source_model.json"
            hashes.append(_snapshot(args.model or MODELS[kind], model))
        result = execute(kind, source, model, out)
        raw = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False)
        (out / "result.json").write_text(raw + "\n", encoding="utf-8")
        metrics, plot = describe(kind, result)
        if plot:
            _write(out / "profile.tsv", plot)
        _write(out / "analysis.tsv", [("status", "OK", ""), ("analysis", kind, ""),
                                      ("sha256", hashes[0], hashes[1] if len(hashes) > 1 else ""), *metrics])
        return 0
    except Exception as error:
        (out / "launcher_error.txt").write_text(traceback.format_exc(), encoding="utf-8")
        _write(out / "analysis.tsv", [("status", "ERROR", ""), ("analysis", kind, ""),
                                      ("error", str(error), "")])
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
