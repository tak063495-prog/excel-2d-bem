"""Profile the same Darcy solve; collect counters separately from benchmark timings."""

import json
import sys
from collections import Counter
from pathlib import Path
from time import perf_counter

from elasticbem.hydraulic_fmm import HydraulicCollocation
from elasticbem.hydraulic_translation import HydraulicTranslations
from darcy3d import run


def profile(n):
    stats = Counter()
    init = HydraulicCollocation.__init__
    matrix = HydraulicTranslations.matrix
    apply = HydraulicCollocation._far

    def timed_matrix(self, key, shift):
        hit = (shift, key) in self.cache
        start = perf_counter()
        result = matrix(self, key, shift)
        if not hit:
            stats["matrix_builds"] += 1
            stats["matrix_build_seconds"] += perf_counter() - start
        return result

    def timed_far(self, h, j, shift):
        start = perf_counter()
        result = apply(self, h, j, shift)
        stats["far_calls"] += 1
        stats["far_seconds"] += perf_counter() - start
        return result

    def timed_init(self, *args, **kwargs):
        init(self, *args, **kwargs)
        for name in ("near_pairs", "far_pairs", "near_blocks", "far_blocks"):
            stats[name] = self.plan.stats()[name]
        t = self.translations
        stats["translation_keys"] = len(t.groups) if t else 0
        stats["cached_translation_keys"] = len(t.cache) if t else 0
        stats["cache_bytes"] = t.bytes if t else 0
        stats["orientation_tables_bytes"] = (
            sum(sum(x.nbytes for x in group[4:]) for group in t.groups) if t else 0
        )
        if t is not None and hasattr(t, "maps"):
            stats["orientation_tables_bytes"] = (
                t.maps.nbytes + t.inverses.nbytes + t.signs.nbytes
            )
        stats["projected_sparse_bytes"] = sum(
            x.nbytes
            for pair in getattr(self, "projected", {}).values()
            for m in pair
            for x in (m.data, m.indices, m.indptr)
        )
        links = [B for _, _, B in self.m2m + self.l2l]
        stats["tree_transfer_bytes"] = sum(
            B.nbytes for B in {id(B): B for B in links}.values()
        )
        stats["near_values_bytes"] = self.single.data.nbytes + self.double.data.nbytes

    HydraulicTranslations.matrix = timed_matrix
    HydraulicCollocation._far = timed_far
    HydraulicCollocation.__init__ = timed_init
    try:
        result = run(n, "fmm")
    finally:
        HydraulicTranslations.matrix = matrix
        HydraulicCollocation._far = apply
        HydraulicCollocation.__init__ = init
    return dict(result=result, counters=dict(stats))


if __name__ == "__main__":
    Path(sys.argv[2]).write_text(json.dumps(profile(int(sys.argv[1])), indent=2) + "\n")
