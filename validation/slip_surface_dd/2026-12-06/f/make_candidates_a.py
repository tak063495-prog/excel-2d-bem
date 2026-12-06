"""(a) grid circles (shared geometry). Writes f-candidates-a.json."""
import json, os
from common_f import *  # noqa
rows = []
for ex in E_X:
    for xx in X_X:
        E, X = np.array([ex, ground_y(ex)]), np.array([xx, ground_y(xx)])
        for dd in DTH:
            c = circle_for_sweep(E, X, dd)
            if c is not None:
                rows.append(dict(id=f"g-E{ex:g}-X{xx:g}-t{dd:g}", source="grid-sweep", entry=E, exit=X, **c))
        for yl in Y_LOW:
            c = circle_for_low(E, X, yl)
            if c is not None:
                rows.append(dict(id=f"g-E{ex:g}-X{xx:g}-y{yl:g}", source="grid-deep", entry=E, exit=X, target_low_m=yl, **c))
write_json(os.path.join(HERE, "f-candidates-a.json"), dict(rule=__doc__, E_x=E_X, X_x=X_X, sweeps_deg=DTH, lows=Y_LOW, rows=rows))
print(len(rows), "valid grid circles")
import collections; print(collections.Counter(r['source'] for r in rows)); print(sorted(round(r['min_y_m'], 1) for r in rows))
