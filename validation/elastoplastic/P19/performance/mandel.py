import json, sys
from pathlib import Path
from drainage import drainage_step
from verify_hydro import peak_kib

if __name__ == "__main__":
    r = drainage_step(True, panels=int(sys.argv[2]), backend=sys.argv[1])
    r["peak_rss_KiB"] = peak_kib()
    Path(sys.argv[3]).write_text(json.dumps(r) + "\n")
