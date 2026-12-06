"""cProfile of the full T-9 contact build (cut_model + ClosedInterface), dense, THREADS (default 1)."""
import cProfile, json, os, pstats, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "g"), os.path.join(HERE, "..", "d"), os.path.join(HERE, "..", "f"), os.path.join(HERE, "..")]
from threadpoolctl import threadpool_limits
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.contact import ClosedInterface
from make_candidates_all import line_of
from run_c2_verify_opening import MATERIAL, CONDITIONS
from run_v1 import MANIFEST
gid, chord, sp = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
geo = next(g for g in json.load(open(os.path.join(HERE, "..", "f", "f-candidates-all.json")))["geometries"] if g["gid"] == gid)
line = line_of(geo, chord)
with threadpool_limits(limits=int(os.environ.get("THREADS", "1"))):
    pr = cProfile.Profile(); t = time.time(); pr.enable()
    closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, sp, end_spacing=.0625, grading=.5))
    pr.disable(); print("contact build s", round(time.time() - t, 1), "n", closed.boundary.n, "count", closed.count)
    pstats.Stats(pr).sort_stats("cumulative").print_stats(35)
