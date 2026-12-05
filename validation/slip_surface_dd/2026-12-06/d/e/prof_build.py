import cProfile, pstats, json, math, os, sys
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0]=[HERE, os.path.join(HERE,"..")]
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.slip_surface_dd.contact import ClosedInterface
from elasticbem.slip_surface_dd.geometry import cut_model
from run_c2_verify_opening import MATERIAL, CONDITIONS
from run_v1 import MANIFEST
d1=json.load(open(os.path.join(HERE,"d1-fit-lines.json")))
row=next(r for r in d1["rows"] if r["case"]=="Case4" and r["source"]=="b1-refined")
line=np.asarray(row["fits"]["circle"]["line_m"],float)
with threadpool_limits(1):
    m=cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .25, end_spacing=.0625)
    cProfile.run("ClosedInterface(m)", "/tmp/prof_d.out")
pstats.Stats("/tmp/prof_d.out").sort_stats("cumulative").print_stats(25)
