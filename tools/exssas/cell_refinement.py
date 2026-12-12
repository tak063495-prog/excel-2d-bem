"""Nested longest-edge subdivisions for cellwise-constant plastic BEM sources.

Each support is integrated independently. A midpoint on a neighbour's edge
does not introduce an interface condition or a new boundary unknown.
"""
from collections import defaultdict
import math

import numpy as np


def _edge(vertices):
    v = np.asarray(vertices, dtype=float)
    if v.shape != (3, 2) or not np.isfinite(v).all():
        raise ValueError("Local refinement requires finite triangles")
    longest = np.argmax(np.linalg.norm(np.roll(v, -1, axis=0)-v, axis=1))
    return np.roll(v, -longest, axis=0)


def apply_splits(regions, generations, max_unknowns):
    """Replay global cell IDs in region-major order, before material assembly."""
    if not 1 <= len(generations) <= 5:
        raise ValueError("Expected one to five local refinement generations")
    for generation in generations:
        count = sum(len(r["plastic_support"]) for r in regions)
        splits = {}
        for index, fraction in generation:
            if (type(index) is not int or not 0 <= index < count or index in splits
                    or not math.isfinite(fraction) or not .4 <= fraction <= .6):
                raise ValueError("Invalid local cell split")
            splits[index] = fraction
        if not splits:
            raise ValueError("Local refinement requires at least one marked cell")
        # Reject oversized growth before allocating children. The coupled
        # solver separately checks the full boundary + plastic memory budget.
        if 4*(count + len(splits)) > max_unknowns:
            raise MemoryError("Local plastic partition exceeds unknown budget")
        index = 0
        for region in regions:
            refined = []
            for cell in region["plastic_support"]:
                if index in splits:
                    a, b, c = _edge(cell["vertices"])
                    mid = a + splits[index]*(b-a)
                    refined.extend(dict(vertices=np.asarray(tri).tolist())
                                   for tri in ((a, mid, c), (mid, b, c)))
                else:
                    refined.append(cell)
                index += 1
            region["plastic_support"] = refined


def plan_refinement(model, audit):
    """Mark the cells with at least half the peak and retain prior peak sites."""
    supports = [s for r in model["regions"] for s in r["plastic_support"]]
    indicators = np.asarray(audit["cell_maximum_normalized_yield_excess"], dtype=float)
    if (indicators.shape != (len(supports),) or not len(supports)
            or not np.isfinite(indicators).all() or np.min(indicators) < 0
            or np.max(indicators) != audit["maximum_normalized_yield_excess"]):
        raise ValueError("Incomplete local spatial indicators")
    # If no sample exceeds yield, bisect every cell for the second check.
    marked = np.flatnonzero(indicators >= .5*np.max(indicators))
    probes = defaultdict(list)
    for site in [*audit["retained_points"], audit["worst"]]:
        if site is not None and site["point"] not in probes[site["cell"]]:
            probes[site["cell"]].append(site["point"])

    if sum(map(len, probes.values())) > 5:
        raise ValueError("At most five earlier peak sites can precede a refinement")
    splits = []
    for index in marked:
        a, b, c = _edge(supports[index]["vertices"])
        # A centre-to-vertex ray can coincide with the new median. Keep a
        # retained point strictly inside one child, never on a source jump.
        ratios = []
        for point in probes[index]:
            u, v = np.linalg.solve(np.column_stack((a-c, b-c)), np.asarray(point)-c)
            ratios.append(v/(u+v))
        fraction = next(f for f in (.5, .45, .55, .4, .6, .475, .525)
                        if all(abs(f-r) > 1e-6 for r in ratios))
        splits.append([int(index), fraction])
    points = [point for sites in probes.values() for point in sites]
    return splits, points
