# P17 Biot fundamental solution

The implementation provides a 3×3 plane-strain or 4×4 three-dimensional Green tensor for one backward-Euler step in a homogeneous isotropic medium. The input vector comprises body force and fluid source rate. The output vector comprises displacement and pore pressure. The pressure datum for pure 2D Laplace flow and the elastic logarithmic reference require the corresponding boundary or far-field normalization.

## Derivation

Write H = λ + 2μ and c = (S + α²/H)/dt. The increment operator on (u,p) has rows

```
−μ Δu − (λ+μ) grad div u + α grad p
α div u / dt + S p / dt − D Δp
```

The lower right Schur symbol is D |ξ|² + c. Let Y be its scalar Green function, F satisfy −ΔF = Y, and J satisfy −ΔJ = F. With L the scalar Laplace kernel and −ΔB = L, take F = (L − D Y)/c and J = (B − D F)/c. The blocks are Kelvin + α² Hess J/(dt H²), −α grad F/H, −α (grad F)ᵀ/(dt H), and Y. For α=0 only the Kelvin and scalar terms remain, with an explicit Laplace branch at S=0. Weighted reciprocity uses W = diag(I,−dt); W G(x) = (W G(−x))ᵀ.

For each row (v,w) of G(x−y), the adjoint boundary traction is (C ε_y(v) + αw I/dt)n. The pressure conormal is D ∂ₙw. Green's identity adds the single layer with (t,−j_pressure) and subtracts the double layer with (u,p). Here t is total traction and j_pressure removes the known gravity contribution from the total Darcy flux. The limiting smooth-boundary coefficient is I/2 on the interior BIE. The ordinary kernel evaluator takes a nonzero offset and the boundary evaluator returns the off-boundary conormals.

The fluid volume right-hand side is q + (S p_old + α div u_old)/dt. Nonuniform previous states require their interior information. This is the resolvent of a discrete BE increment with real positive dt. A continuous Laplace-in-time formulation has its own transform parameter, transformed data and inversion.

## Reproduction and coverage

```sh
PYTHONPATH=source/elastic_bem_unified python validation/elastoplastic/P17/check.py validation/elastoplastic/P17/report.json
```

The kernel report includes finite-difference PDE and derivative checks, small-sphere point-source normalization, signed planar trace jumps, weighted reciprocity, Kelvin/Laplace limits, compact smooth load convolution and affine boundary-plus-history reconstruction in both dimensions. The inherited Terzaghi and Mandel regressions exercise the existing P13/P14 solver. P17 does not yet have a finite-domain collocation solver with this coupled kernel, so direct kernel-based Terzaghi/Mandel comparisons and their refinement gates remain open. The formal P16 prerequisite on the current main specification remains open.

All 16 selected inherited checks passed, including the existing Terzaghi and Mandel history regressions. See [metrics](legacy_regression.json) and [log](legacy_regression.log).
