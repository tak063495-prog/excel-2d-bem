# Circular Tresca reference and independent radial check

The reference is the exact circular quarter-annulus, a=1 m, b=2 m,
E=30000 kPa, nu=0.3, c=10 kPa, phi=psi=0, plane strain, zero weight.
Stress is tensile-positive; inner pressure imposes sigma_r(a)=-p and the
outer boundary is free. The production BEM boundary uses straight chords,
so its geometry error is included in the comparison.

Radial equilibrium gives

    sigma_r' + (sigma_r - sigma_theta)/r = 0.

In the plastic zone sigma_theta-sigma_r=2c, hence
sigma_r=2c log(r/a)-p. Matching an elastic outer ring at r=rp gives

    p = 2c log(rp/a) + c(1-rp^2/b^2).

First yield is p=c(1-a^2/b^2)=7.5 kPa. The limiting pressure when
rp=b is 2c log(b/a)=13.8629436 kPa; it does not determine a unique limiting
displacement. For a partially plastic state, the outer stresses are
sigma_r=A-B/r^2, sigma_theta=A+B/r^2, A=c rp^2/b^2, B=c rp^2.
Before first yield, A=p a^2/(b^2-a^2) and B=A b^2 instead.
Here the axial principal stress stays intermediate, no axial plastic strain
is generated, and sigma_z=nu(sigma_r+sigma_theta).

With K=(1+nu)(1-2nu)/E, displacement outside the plastic zone is

    u(r)=(1+nu)/E * [(1-2nu) A r + B/r].

Plastic incompressibility and radial compatibility imply

    (r u)' = 2K r(sigma_r+c),
    r u(r) = rp u(rp) + K[r^2 sigma_r(r)-rp^2 sigma_r(rp)].

The hoop plastic strain is u/r-[sigma_theta-nu(sigma_r+sigma_z)]/E.
For this monotone associated Tresca path, sigma:epsilon_p=2c epsilon_p_theta,
so the **quarter-domain** plastic work per unit out-of-plane length is

    W = pi c integral_a^rp epsilon_p_theta(r) r dr.

This is kN m/m; a full circular domain has four times this work. At p=10,
rp=1.195663759 m and W=0.0007750880588 kN m/m.

`radial_tresca.py` independently solves the radial weak form with linear
displacement elements, three Gauss points and full fixed-parent plastic
histories. It uses no BEM kernels, source supports or analytic formula in
assembly/solution. The exact MC point integrator is explicitly shared with
P3; this is an independent global discretization, not an independent
constitutive implementation. All nodes are unknown; pressure acts at the
inner endpoint and the outer endpoint is naturally free.

At first yield, an elastic tangent need not decrease the residual norm.
The initial residual-merit failure and its exact source hashes are retained
in `../probes/independent_radial_FE/initial_residual_merit_failure.json` and
`radial_initial`. The validated solver also permits descent of the associated
incremental potential: elastic stored energy plus plastic dissipation minus
pressure work. Its gradient and tangent agree with independent differences
to 1.21e-9 and 1.41e-9. This potential is **not** used for the nonassociated
slopes or for the BEM controller. The root tolerance remains 1e-12.

For 64/128/256 radial elements, the volume-weighted Gauss stress relative
errors are 1.324%/0.662%/0.331%; plastic-work errors are
0.172%/0.00876%/0.00254%. Displacement errors at the five fixed query radii
are 0.0131%/0.00180%/0.000428%. Raw point stress errors are nonmonotone
(0.801%/1.156%/0.513%), as query locations move relative to piecewise linear
strain cells; coarse agreement is not used as evidence of convergence.

Run from the repository root:

```powershell
python validation/elastoplastic/P8/reference/run_radial_reference.py
```

The radial check also sums sigma_new:delta_epsilon_p over every accepted
increment and verifies agreement with its endpoint work on this coaxial,
monotone path. Endpoint work is not substituted for cumulative dissipation
in general rotating-flow BEM histories.

The comparison is recorded in `../probes/independent_radial_FE/report.json`.
It cross-checks the reference fields and work and does not mark the BEM or
the overall P8 phase as passing.
