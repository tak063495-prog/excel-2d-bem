"""Reproduce the pre-extension Python baseline with recorded process resources.

Run from any directory with Python, numpy, scipy, threadpoolctl and psutil.
No previously recorded result is counted as an execution in this run.
"""
import hashlib
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

import numpy as np
import psutil
import scipy
from threadpoolctl import threadpool_info

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
OUT = REPO / 'validation/elastoplastic/P0'


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'logs').mkdir(exist_ok=True)
    (ROOT / 'validation').mkdir(exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MKL_NUM_THREADS='1', BLIS_NUM_THREADS='1', PYTHONUTF8='1')
    cases = []
    generated = {'verify.py':'verification.json', 'verify_fmm3d.py':'fmm3d.json',
                 'verify_curved3d.py':'curved_tri6_fine.json',
                 'verify_baseline_edges.py':'baseline_edges.json'}
    for script in ['verify.py', 'verify_fmm3d.py', 'verify_curved3d.py', 'verify_baseline_edges.py']:
        (ROOT / 'validation' / generated[script]).unlink(missing_ok=True)
        start = time.perf_counter()
        rss = 0
        with (OUT / 'logs' / (script + '.log')).open('w', encoding='utf-8') as log:
            child = subprocess.Popen([sys.executable, '-u', str(ROOT / script)],
                                     cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
            process = psutil.Process(child.pid)
            while child.poll() is None:
                try:
                    # Windows venv python.exe is a launcher; measure its real child too.
                    tree = [process] + process.children(recursive=True)
                    rss = max(rss, sum(p.memory_info().rss for p in tree))
                except psutil.NoSuchProcess:
                    pass
                time.sleep(.1)
        case = dict(script=script, status='PASS' if child.returncode == 0 else 'FAIL',
                    exit_code=child.returncode, seconds=time.perf_counter()-start,
                    peak_rss_bytes=rss, command=f'{sys.executable} -u {script}')
        cases.append(case)
        print(json.dumps(case), flush=True)
    outputs = {}
    for path in sorted((ROOT / 'validation').glob('*.json')):
        if path.name in {'verification.json', 'fmm3d.json', 'curved_tri6_fine.json', 'baseline_edges.json'}:
            outputs[path.name] = json.loads(path.read_text(encoding='utf-8'))
    tracked = subprocess.check_output(['git', 'ls-files', 'source/elastic_bem_unified/validation'], cwd=REPO, text=True).splitlines()
    report = dict(phase='P0', verified_at=datetime.now(timezone.utc).isoformat(),
                  status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',
                  source_sha=subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=REPO, text=True).strip(),
                  working_tree_changes=subprocess.check_output(['git','status','--porcelain'],cwd=REPO,text=True).splitlines(),
                  source_hashes={str(p.relative_to(REPO)): hashlib.sha256(p.read_bytes()).hexdigest()
                                 for p in sorted((ROOT/'elasticbem').glob('*.py'))},
                  environment=dict(python=sys.version, platform=platform.platform(),
                                   processor=platform.processor(), cpu_count=os.cpu_count(),
                                   numpy=np.__version__, scipy=scipy.__version__, psutil=psutil.__version__,
                                   requested_blas_threads=1, parent_blas=threadpool_info()),
                  previously_tracked_validation_files=tracked,
                  historical_missing_references=['migration_regression.json (legacy source/reference absent)'],
                  cases=cases, outputs=outputs)
    (OUT/'report.json').write_text(json.dumps(report, indent=2, allow_nan=False), encoding='utf-8')
    return 0 if report['status']=='PASS' else 1


if __name__ == '__main__':
    raise SystemExit(main())
