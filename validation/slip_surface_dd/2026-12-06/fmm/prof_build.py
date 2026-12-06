"""Profile the ClosedInterface build (dense) for one T-9 candidate: sizes and time split."""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
G = os.path.join(HERE, "..", "g")
sys.path[:0] = [G, os.path.join(HERE, "..", "d"), os.path.join(HERE, "..", "f"), os.path.join(HERE, "..")]
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.model import BoundaryActions
from make_candidates_all import line_of
from run_c2_verify_opening import MATERIAL, CONDITIONS
from run_v1 import MANIFEST
gid, chord, sp = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
cand = json.load(open(os.path.join(HERE, "..", "f", "f-candidates-all.json")))
geo = next(g for g in cand["geometries"] if g["gid"] == gid)
line = line_of(geo, chord)
with threadpool_limits(limits=int(os.environ.get("THREADS", "1"))):
    model = cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, sp, end_spacing=.0625, grading=.5)
    import elasticbem.operators as O, elasticbem.model as Mo
    T = dict(dense=0., choose=0.)
    _D = O.Dense.__init__
    def D(self, *a, **k):
        t = time.time(); _D(self, *a, **k); T['dense'] += time.time() - t
    O.Dense.__init__ = D
    _c = Mo.choose_operator
    def c(*a, **k):
        t = time.time(); r = _c(*a, **k); T['choose'] += time.time() - t; return r
    Mo.choose_operator = c
    t = time.time(); act = BoundaryActions.from_model(model); tb = time.time() - t
    print('choose_operator total s', round(T['choose'], 1), 'of which Dense() assembly s', round(T['dense'], 1))
    print("regions", [(r["mesh"].ne, len(r["mesh"].x), r["selection"]["selected"]) for r in act.regions], "n", act.n, "pairs", len(act.pairs))
    print("operator build s", round(tb, 1))
    t = time.time(); M = np.column_stack([act.matvec(c) for c in np.eye(act.n)]); print("n matvec s", round(time.time() - t, 1))
    from scipy.linalg import lu_factor
    t = time.time(); lu_factor(M); print("lu s", round(time.time() - t, 1))
