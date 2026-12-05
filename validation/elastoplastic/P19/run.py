"""Reproduce the P19 checks in fresh processes; pass an output directory."""

import os
import subprocess
import sys
from pathlib import Path

if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    output = Path(sys.argv[1]).resolve()
    output.mkdir(parents=True, exist_ok=True)
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        PYTHONPATH=str(here.parents[2] / "source/elastic_bem_unified"),
    )
    for script, name in (
        ("check", "layers"),
        ("biot", "biot"),
        ("interfaces", "interfaces"),
        ("transient", "transient"),
        ("coupled", "confined"),
        ("drainage_response", "drainage"),
        ("benchmark", "benchmark"),
    ):
        subprocess.run(
            [
                sys.executable,
                str(here / (script + ".py")),
                str(output / (name + ".json")),
            ],
            check=True,
            env=env,
        )
