# T-9 screening (chord 0.25 m, spacing 0.5 m, arc-length, mc_cap, elastic gravity, F at mechanism)

## Case1: 130/181 reached mechanism

| rank | gid | id | source | min y m | exit x | F_mech | rpfem dist m | status |
|---|---|---|---|---|---|---|---|---|
| 1 | G177 | d:b1-refined-Case1 | d-b1-refined | 3.95 | 16.0 | 0.6858 | 0.27 | FAILED: no convergence in 100  |
| 2 | G117 | b:dp-Case1-w5-8-f0 | b-dp-window | 3.98 | 16.0 | 0.6862 | 0.29 | MECH_STOP(+10) |
| 3 | G076 | a:g-E6-X16-t70 | a-grid-sweep | 3.97 | 16.0 | 0.6878 | 0.27 | MECH_STOP(+10) |
| 4 | G077 | a:g-E6-X16-t90 | a-grid-sweep | 3.75 | 16.0 | 0.6959 | 0.24 | MECH_STOP(+10) |
| 5 | G111 | b:dp-Case1-w2-5-f0 | b-dp-window | 3.77 | 16.0 | 0.7043 | 0.30 | MECH_STOP(+10) |
| 6 | G116 | b:dp-Case3-w2-5-f3 | b-dp-window | 3.75 | 16.0 | 0.7053 | 0.30 | MECH_STOP(+10) |
| 7 | G094 | a:g-E8-X16-t90 | a-grid-sweep | 3.93 | 16.0 | 0.7069 | 0.39 | MECH_STOP(+10) |
| 8 | G149 | c1:E6-X17-y3.5 | c1-below-toe | 3.50 | 17.0 | 0.7117 | 0.36 | MECH_STOP(+10) |
| 9 | G120 | b:dp-Case1-w8-10-f0 | b-dp-window | 4.00 | 16.0 | 0.7124 | 0.45 | MECH_STOP(+10) |
| 10 | G075 | a:g-E6-X16-t50 | a-grid-sweep | 4.00 | 16.0 | 0.7161 | 0.36 | MECH_STOP(+10) |
| 11 | G119 | b:dp-Case4-w5-8-f0 | b-dp-window | 4.00 | 16.0 | 0.7170 | 0.45 | MECH_STOP(+10) |
| 12 | G057 | a:g-E4-X16-t70 | a-grid-sweep | 3.87 | 16.0 | 0.7171 | 0.35 | MECH_STOP(+10) |

best deep (min y<2): G085 a:g-E6-X19.5-t130 min y 2.00 F_mech 0.7751 (rank 54)

best c2 composite: G173 c2:E2-X19.5-yb0.5-k1.25 min y 0.50 F_mech 0.8865 (rank 114)

best c1 below-toe: G149 c1:E6-X17-y3.5 min y 3.50 F_mech 0.7117 (rank 8)

refine: ['G177', 'G117', 'G076', 'G085', 'G149', 'G173']

## Case2: 58/181 reached mechanism

| rank | gid | id | source | min y m | exit x | F_mech | rpfem dist m | status |
|---|---|---|---|---|---|---|---|---|
| 1 | G121 | b:dp-Case4-w8-10-f0 | b-dp-window | 4.00 | 16.0 | 1.3180 | 0.14 | MECH_STOP(+10) |
| 2 | G118 | b:dp-Case2-w5-8-f0 | b-dp-window | 4.00 | 16.0 | 1.3181 | 0.15 | MECH_STOP(+10) |
| 3 | G178 | d:b1-refined-Case2 | d-b1-refined | 4.00 | 16.0 | 1.3201 | 0.15 | FAILED: no convergence in 100  |
| 4 | G180 | d:b1-refined-Case4 | d-b1-refined | 4.00 | 16.0 | 1.3237 | 0.13 | FAILED: no convergence in 100  |
| 5 | G093 | a:g-E8-X16-t70 | a-grid-sweep | 4.00 | 16.0 | 1.3279 | 0.10 | MECH_STOP(+10) |
| 6 | G092 | a:g-E8-X16-t50 | a-grid-sweep | 4.00 | 16.0 | 1.3293 | 0.18 | MECH_STOP(+10) |
| 7 | G119 | b:dp-Case4-w5-8-f0 | b-dp-window | 4.00 | 16.0 | 1.3332 | 0.13 | MECH_STOP(+10) |
| 8 | G120 | b:dp-Case1-w8-10-f0 | b-dp-window | 4.00 | 16.0 | 1.3453 | 0.10 | MECH_STOP(+10) |
| 9 | G094 | a:g-E8-X16-t90 | a-grid-sweep | 3.93 | 16.0 | 1.4066 | 0.15 | MECH_STOP(+10) |
| 10 | G075 | a:g-E6-X16-t50 | a-grid-sweep | 4.00 | 16.0 | 1.4077 | 0.24 | MECH_STOP(+10) |
| 11 | G117 | b:dp-Case1-w5-8-f0 | b-dp-window | 3.98 | 16.0 | 1.4232 | 0.26 | MECH_STOP(+10) |
| 12 | G091 | a:g-E8-X16-t30 | a-grid-sweep | 4.00 | 16.0 | 1.4325 | 0.31 | MECH_STOP(+10) |

best c1 below-toe: G158 c1:E8-X18-y3.5 min y 3.50 F_mech 1.5065 (rank 19)

refine: ['G121', 'G118', 'G178', 'G158']

## Case3: 128/181 reached mechanism

| rank | gid | id | source | min y m | exit x | F_mech | rpfem dist m | status |
|---|---|---|---|---|---|---|---|---|
| 1 | G077 | a:g-E6-X16-t90 | a-grid-sweep | 3.75 | 16.0 | 1.1926 | 0.46 | MECH_STOP(+10) |
| 2 | G111 | b:dp-Case1-w2-5-f0 | b-dp-window | 3.77 | 16.0 | 1.1961 | 0.53 | MECH_STOP(+10) |
| 3 | G177 | d:b1-refined-Case1 | d-b1-refined | 3.95 | 16.0 | 1.1962 | 0.46 | FAILED: no convergence in 100  |
| 4 | G116 | b:dp-Case3-w2-5-f3 | b-dp-window | 3.75 | 16.0 | 1.1968 | 0.54 | MECH_STOP(+10) |
| 5 | G076 | a:g-E6-X16-t70 | a-grid-sweep | 3.97 | 16.0 | 1.2007 | 0.47 | MECH_STOP(+10) |
| 6 | G117 | b:dp-Case1-w5-8-f0 | b-dp-window | 3.98 | 16.0 | 1.2063 | 0.48 | MECH_STOP(+10) |
| 7 | G057 | a:g-E4-X16-t70 | a-grid-sweep | 3.87 | 16.0 | 1.2179 | 0.60 | MECH_STOP(+10) |
| 8 | G149 | c1:E6-X17-y3.5 | c1-below-toe | 3.50 | 17.0 | 1.2207 | 0.47 | MECH_STOP(+10) |
| 9 | G058 | a:g-E4-X16-t90 | a-grid-sweep | 3.51 | 16.0 | 1.2314 | 0.66 | MECH_STOP(+10) |
| 10 | G140 | c1:E4-X17-y3.5 | c1-below-toe | 3.50 | 17.0 | 1.2352 | 0.63 | MECH_STOP(+10) |
| 11 | G115 | b:dp-Case3-w2-5-f2 | b-dp-window | 3.10 | 17.5 | 1.2379 | 0.81 | MECH_STOP(+10) |
| 12 | G144 | c1:E4-X18-y3 | c1-below-toe | 3.00 | 18.0 | 1.2401 | 0.90 | MECH_STOP(+10) |

best deep (min y<2): G046 a:g-E2-X19.5-t110 min y 1.84 F_mech 1.2854 (rank 39)

best c2 composite: G173 c2:E2-X19.5-yb0.5-k1.25 min y 0.50 F_mech 1.3780 (rank 94)

best c1 below-toe: G149 c1:E6-X17-y3.5 min y 3.50 F_mech 1.2207 (rank 8)

refine: ['G077', 'G111', 'G177', 'G046', 'G149', 'G173']

## Case4: 67/178 reached mechanism

| rank | gid | id | source | min y m | exit x | F_mech | rpfem dist m | status |
|---|---|---|---|---|---|---|---|---|
| 1 | G093 | a:g-E8-X16-t70 | a-grid-sweep | 4.00 | 16.0 | 2.2814 | 0.13 | MECH_STOP(+10) |
| 2 | G180 | d:b1-refined-Case4 | d-b1-refined | 4.00 | 16.0 | 2.2819 | 0.16 | FAILED: no convergence in 100  |
| 3 | G119 | b:dp-Case4-w5-8-f0 | b-dp-window | 4.00 | 16.0 | 2.2850 | 0.13 | MECH_STOP(+10) |
| 4 | G121 | b:dp-Case4-w8-10-f0 | b-dp-window | 4.00 | 16.0 | 2.2889 | 0.19 | MECH_STOP(+10) |
| 5 | G118 | b:dp-Case2-w5-8-f0 | b-dp-window | 4.00 | 16.0 | 2.2894 | 0.19 | MECH_STOP(+10) |
| 6 | G178 | d:b1-refined-Case2 | d-b1-refined | 4.00 | 16.0 | 2.2952 | 0.20 | FAILED: no convergence in 100  |
| 7 | G120 | b:dp-Case1-w8-10-f0 | b-dp-window | 4.00 | 16.0 | 2.2993 | 0.10 | MECH_STOP(+10) |
| 8 | G092 | a:g-E8-X16-t50 | a-grid-sweep | 4.00 | 16.0 | 2.3252 | 0.24 | MECH_STOP(+10) |
| 9 | G094 | a:g-E8-X16-t90 | a-grid-sweep | 3.93 | 16.0 | 2.3799 | 0.10 | MECH_STOP(+10) |
| 10 | G075 | a:g-E6-X16-t50 | a-grid-sweep | 4.00 | 16.0 | 2.3906 | 0.18 | MECH_STOP(+10) |
| 11 | G117 | b:dp-Case1-w5-8-f0 | b-dp-window | 3.98 | 16.0 | 2.3923 | 0.13 | MECH_STOP(+10) |
| 12 | G076 | a:g-E6-X16-t70 | a-grid-sweep | 3.97 | 16.0 | 2.4393 | 0.16 | MECH_STOP(+10) |

best c1 below-toe: G158 c1:E8-X18-y3.5 min y 3.50 F_mech 2.5554 (rank 19)

refine: ['G093', 'G180', 'G119', 'G158']
