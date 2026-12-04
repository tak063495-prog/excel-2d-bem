# Boundary strain-map roundoff repair

A closed faceted quarter-annulus with interior points about 0.00347 m from its boundary exposed a numerical failure before nonlinear solution. Forming a rounded global quadrature coordinate and then subtracting the target made column changes exceed the original per-element tolerance. Ordinary summation added further roundoff.

After the existing Gauss/DE attempts fail, 2D elements now retry the same DE rules with element-local source-target vectors and `math.fsum` reductions. Passing elements keep their original arithmetic. Physical tolerances, two consecutive checks and point budgets are unchanged. Failed stricter tolerances still raise; diagnostics now include point, element and error.

Frozen numerical commit: `a23ed2968fe1ac144fef5542ae8db5b863541d17`. Regression: **7 repaired/baseline points**, including 4 old failures and 3 byte-identical old passes; affine strain maximum error 4.96e-19, independent fresh-field strain relative difference 1.67e-15. All **6 existing** plane-strain/plane-stress/3D cases, each with and without gravity, pass. `review.json` records the post-regression static review.

Run from repository root with NumPy/SciPy/threadpoolctl:

```powershell
python source/elastic_bem_unified/verify_boundary_map_roundoff.py
python validation/interior_map_roundoff/check_existing.py
```

BLAS is restricted to one thread. `reference/baseline_map_c3191ef.py` is an archived validation baseline, not a selectable production path. The fixture contains geometry and query points only. This repair does **not** mark P8 complete or establish collapse/Fs.
