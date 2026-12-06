# T-9 screening (chord 0.25 m, spacing 0.5 m, arc-length, mc_cap, elastic gravity, F at mechanism)

## Case1: 30/33 reached mechanism

| rank | gid | id | source | min y m | exit x | F_mech | rpfem dist m | status |
|---|---|---|---|---|---|---|---|---|
| 1 | G177 | d:b1-refined-Case1 | d-b1-refined | 3.95 | 16.0 | 0.6858 | 0.27 | FAILED: no convergence in 100  |
| 2 | G180 | d:b1-refined-Case4 | d-b1-refined | 4.00 | 16.0 | 0.7318 | 0.49 | FAILED: no convergence in 100  |
| 3 | G178 | d:b1-refined-Case2 | d-b1-refined | 4.00 | 16.0 | 0.7580 | 0.56 | FAILED: no convergence in 100  |
| 4 | G020 | a:g-E1-X19.5-t90 | a-grid-sweep | 2.50 | 19.5 | 0.8020 | 1.62 | MECH_STOP(+10) |
| 5 | G007 | a:g-E1-X16-t50 | a-grid-sweep | 3.97 | 16.0 | 0.8039 | 0.49 | FAILED: no convergence in 100  |
| 6 | G008 | a:g-E1-X16-t70 | a-grid-sweep | 3.63 | 16.0 | 0.8060 | 0.63 | FAILED: no convergence in 100  |
| 7 | G014 | a:g-E1-X18-t90 | a-grid-sweep | 2.75 | 18.0 | 0.8082 | 1.28 | MECH_STOP(+10) |
| 8 | G013 | a:g-E1-X18-t70 | a-grid-sweep | 3.42 | 18.0 | 0.8109 | 0.81 | FAILED: no convergence in 100  |
| 9 | G021 | a:g-E1-X19.5-t110 | a-grid-sweep | 1.61 | 19.5 | 0.8243 | 2.27 | MECH_STOP(+10) |
| 10 | G019 | a:g-E1-X19.5-t70 | a-grid-sweep | 3.26 | 19.5 | 0.8257 | 0.97 | MECH_STOP(+10) |
| 11 | G006 | a:g-E1-X16-t30 | a-grid-sweep | 4.00 | 16.0 | 0.8435 | 0.45 | FAILED: no convergence in 100  |
| 12 | G009 | a:g-E1-X16-t90 | a-grid-sweep | 3.08 | 16.0 | 0.8476 | 0.84 | FAILED: no convergence in 100  |

best deep (min y<2): G021 a:g-E1-X19.5-t110 min y 1.61 F_mech 0.8243 (rank 9)

best c2 composite: G173 c2:E2-X19.5-yb0.5-k1.25 min y 0.50 F_mech 0.8865 (rank 16)

refine: ['G177', 'G180', 'G178', 'G021']

## Case2: 12/18 reached mechanism

| rank | gid | id | source | min y m | exit x | F_mech | rpfem dist m | status |
|---|---|---|---|---|---|---|---|---|
| 1 | G178 | d:b1-refined-Case2 | d-b1-refined | 4.00 | 16.0 | 1.3201 | 0.15 | FAILED: no convergence in 100  |
| 2 | G180 | d:b1-refined-Case4 | d-b1-refined | 4.00 | 16.0 | 1.3237 | 0.13 | FAILED: no convergence in 100  |
| 3 | G177 | d:b1-refined-Case1 | d-b1-refined | 3.95 | 16.0 | 1.4593 | 0.32 | FAILED: no convergence in 100  |
| 4 | G006 | a:g-E1-X16-t30 | a-grid-sweep | 4.00 | 16.0 | 1.8663 | 0.46 | FAILED: no convergence in 100  |
| 5 | G007 | a:g-E1-X16-t50 | a-grid-sweep | 3.97 | 16.0 | 1.9179 | 0.60 | FAILED: no convergence in 100  |
| 6 | G012 | a:g-E1-X18-t50 | a-grid-sweep | 3.90 | 18.0 | 1.9448 | 0.60 | FAILED: no convergence in 100  |
| 7 | G019 | a:g-E1-X19.5-t70 | a-grid-sweep | 3.26 | 19.5 | 1.9704 | 1.26 | MECH_STOP(+10) |
| 8 | G018 | a:g-E1-X19.5-t50 | a-grid-sweep | 3.83 | 19.5 | 1.9819 | 0.62 | MECH_STOP(+10) |
| 9 | G013 | a:g-E1-X18-t70 | a-grid-sweep | 3.42 | 18.0 | 1.9820 | 1.09 | MECH_STOP(+10) |
| 10 | G008 | a:g-E1-X16-t70 | a-grid-sweep | 3.63 | 16.0 | 2.0569 | 0.81 | FAILED: no convergence in 100  |
| 11 | G020 | a:g-E1-X19.5-t90 | a-grid-sweep | 2.50 | 19.5 | 2.0745 | 1.93 | MECH_STOP(+10) |
| 12 | G014 | a:g-E1-X18-t90 | a-grid-sweep | 2.75 | 18.0 | 2.1222 | 1.58 | MECH_STOP(+10) |

refine: ['G178', 'G180', 'G177']

## Case3: 16/18 reached mechanism

| rank | gid | id | source | min y m | exit x | F_mech | rpfem dist m | status |
|---|---|---|---|---|---|---|---|---|
| 1 | G177 | d:b1-refined-Case1 | d-b1-refined | 3.95 | 16.0 | 1.1962 | 0.46 | FAILED: no convergence in 100  |
| 2 | G020 | a:g-E1-X19.5-t90 | a-grid-sweep | 2.50 | 19.5 | 1.3108 | 1.69 | MECH_STOP(+10) |
| 3 | G014 | a:g-E1-X18-t90 | a-grid-sweep | 2.75 | 18.0 | 1.3152 | 1.40 | MECH_STOP(+10) |
| 4 | G008 | a:g-E1-X16-t70 | a-grid-sweep | 3.63 | 16.0 | 1.3265 | 0.97 | FAILED: no convergence in 100  |
| 5 | G180 | d:b1-refined-Case4 | d-b1-refined | 4.00 | 16.0 | 1.3280 | 0.78 | FAILED: no convergence in 100  |
| 6 | G007 | a:g-E1-X16-t50 | a-grid-sweep | 3.97 | 16.0 | 1.3521 | 0.85 | FAILED: no convergence in 100  |
| 7 | G013 | a:g-E1-X18-t70 | a-grid-sweep | 3.42 | 18.0 | 1.3525 | 1.01 | MECH_STOP(+10) |
| 8 | G019 | a:g-E1-X19.5-t70 | a-grid-sweep | 3.26 | 19.5 | 1.3867 | 1.13 | MECH_STOP(+10) |
| 9 | G178 | d:b1-refined-Case2 | d-b1-refined | 4.00 | 16.0 | 1.3872 | 0.86 | FAILED: no convergence in 100  |
| 10 | G006 | a:g-E1-X16-t30 | a-grid-sweep | 4.00 | 16.0 | 1.4518 | 0.76 | FAILED: no convergence in 100  |
| 11 | G012 | a:g-E1-X18-t50 | a-grid-sweep | 3.90 | 18.0 | 1.4776 | 0.75 | MECH_STOP(+10) |
| 12 | G176 | c2:E4-X19.5-yb0.5-k1 | c2-base-composite | 0.50 | 19.5 | 1.5436 | 3.08 | FAILED: no convergence in 100  |

best deep (min y<2): G176 c2:E4-X19.5-yb0.5-k1 min y 0.50 F_mech 1.5436 (rank 12)

best c2 composite: G176 c2:E4-X19.5-yb0.5-k1 min y 0.50 F_mech 1.5436 (rank 12)

refine: ['G177', 'G020', 'G014', 'G176']

## Case4: 12/16 reached mechanism

| rank | gid | id | source | min y m | exit x | F_mech | rpfem dist m | status |
|---|---|---|---|---|---|---|---|---|
| 1 | G180 | d:b1-refined-Case4 | d-b1-refined | 4.00 | 16.0 | 2.2819 | 0.16 | FAILED: no convergence in 100  |
| 2 | G178 | d:b1-refined-Case2 | d-b1-refined | 4.00 | 16.0 | 2.2952 | 0.20 | FAILED: no convergence in 100  |
| 3 | G177 | d:b1-refined-Case1 | d-b1-refined | 3.95 | 16.0 | 2.4404 | 0.17 | FAILED: no convergence in 100  |
| 4 | G006 | a:g-E1-X16-t30 | a-grid-sweep | 4.00 | 16.0 | 3.1047 | 0.30 | FAILED: no convergence in 100  |
| 5 | G007 | a:g-E1-X16-t50 | a-grid-sweep | 3.97 | 16.0 | 3.1512 | 0.33 | FAILED: no convergence in 100  |
| 6 | G012 | a:g-E1-X18-t50 | a-grid-sweep | 3.90 | 18.0 | 3.2267 | 0.34 | MECH_STOP(+10) |
| 7 | G019 | a:g-E1-X19.5-t70 | a-grid-sweep | 3.26 | 19.5 | 3.2391 | 1.00 | MECH_STOP(+10) |
| 8 | G013 | a:g-E1-X18-t70 | a-grid-sweep | 3.42 | 18.0 | 3.2445 | 0.80 | MECH_STOP(+10) |
| 9 | G018 | a:g-E1-X19.5-t50 | a-grid-sweep | 3.83 | 19.5 | 3.3085 | 0.37 | MECH_STOP(+10) |
| 10 | G008 | a:g-E1-X16-t70 | a-grid-sweep | 3.63 | 16.0 | 3.3449 | 0.50 | FAILED: no convergence in 100  |
| 11 | G020 | a:g-E1-X19.5-t90 | a-grid-sweep | 2.50 | 19.5 | 3.3678 | 1.65 | MECH_STOP(+10) |
| 12 | G014 | a:g-E1-X18-t90 | a-grid-sweep | 2.75 | 18.0 | 3.4370 | 1.27 | MECH_STOP(+10) |

refine: ['G180', 'G178', 'G177']
