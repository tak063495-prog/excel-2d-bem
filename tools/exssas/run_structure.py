"""Run elastic load combinations from an Excel model.json and a case file."""
import argparse
import json
from pathlib import Path
from elasticbem.structure import analyze


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", type=Path)
    p.add_argument("loads", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    model, loads = [json.loads(f.read_text(encoding="utf-8-sig")) for f in (a.model, a.loads)]
    data = analyze(model, **loads)
    with a.output.open("x", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2, allow_nan=False)


if __name__ == "__main__":
    main()
