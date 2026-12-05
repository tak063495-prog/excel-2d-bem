# P18 Fixed u–p operator elimination

`CoupledElimination` factors a fixed dense matrix B once. With accepted history and applied loads in b, it evaluates the observation intercept L B⁻¹ b and the plastic action (L B⁻¹ Q + R) P, then recovers the full state and audits B y − b − Q P. Q and R include the discretization's plastic source and local observation terms. The API uses triangular solves and supports unsymmetric matrices. It leaves constitutive trials and accepted histories with the caller.

On the existing split-operator BEM, `FixedStressBEM.advance(..., reduced=True)` eliminates the projected total volumetric strains and factors I − F E, with E mapping pressure to strain and F mapping the strain increment to pressure. Changing dt, hydraulic boundary kind, mass projection or source representation rebuilds the factorization. Construct a new coupled model for changes to mechanical BC types, material parameters, geometry, hydraulic conductivity, interface topology or support partitions. Prescribed hydraulic BC values contribute to the right-hand side.

For prescribed plastic eigenstress P = C:εp, the mechanical solution adds its boundary source and interior action, including the local stress term. For the compression-positive pressure convention, effective stress is σ′ = σ + α p I. Total volumetric strain uses tr(σ′ + P)/(3 Kd). This keeps the mass coupling on total strain. The conservative pressure projection preserves the pressure integral used by the fluid mass constraint. The independent ledger continues to check the committed affine state, boundary flux and physical production against the original tolerance.

Accepted pressure and total strain are read from the caller's prior state; a trial advance returns a candidate and audits equilibrium and mass before returning.

## Reproduction

```sh
OPENBLAS_NUM_THREADS=1 PYTHONPATH=source/elastic_bem_unified python validation/elastoplastic/P18/check.py validation/elastoplastic/P18/report.json
```

The regressions compare a nonsymmetric coupled algebraic system, Exact MC loading/unloading in a coupled strain cell for associated and nonassociated flow, and dense BEM histories with prescribed plastic eigenstress in plane strain and 3D. They compare full and condensed stress, pressure, strain, accepted history, and physical residuals. Cache checks exercise time-step changes in 2D and 3D and a 2D Neumann-to-Dirichlet switch about a hydrostatic reference state.

The BEM verification prescribes plastic eigenstress histories. The Exact MC verification drives the condensed operator at strain-cell level. A finite-domain nonlinear hydroplastic solve that closes the MC update through BEM and uses the P17 coupled Green tensor remains outside the verified scope. The P18 phase gate remains undetermined pending the full P15/P17 prerequisites and validation.

All 16 selected inherited checks passed, including the existing Terzaghi and Mandel history regressions. See [metrics](legacy_regression.json) and [log](legacy_regression.log).

The existing dry mechanics regressions passed 28 Exact MC constitutive checks and eight 2D elastic-elimination checks, including the directional tangent comparisons. See [mechanical test results](mechanical_regression.json).

The maximum full/reduced relative history difference was 4.2e−13 across the BEM cases. The maximum relative mass residual was 4.7e−10 and no cache reuse checks differed from expectation. See [P18 metrics](report.json) and [regression log](check.log).
