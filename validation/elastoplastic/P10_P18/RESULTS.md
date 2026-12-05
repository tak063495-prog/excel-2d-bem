# P10–P18 integration

The common tree retains the P10–P14, P15–P16, P17 and P18 feature branch histories. The cross-branch test can be run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 PYTHONPATH=source/elastic_bem_unified python validation/elastoplastic/P10_P18/check.py validation/elastoplastic/P10_P18/report.json
```

* HydroplasticBEM advances a hydraulic state and the committed Exact MC history for each support. Every nonlinear trial evaluates the mechanical and hydraulic equations. The test exercises both the monolithic and condensed responses, plastic loading, iteration-budget rejection and three independent strength-reduction drainage modes.
* BiotDomainStep uses the P17 coupled Green function for a finite, homogeneous plane-strain region with mixed boundary conditions, backward-Euler history, constant eigenstress per support, and an optional load-controlled rigid plate. Its history export samples pressure and displacement divergence at the affine support nodes. The regression transfers an accepted spatial history to a second increment.
* The Terzaghi and Mandel fixtures use the same model builders as the inherited time-history tests. Independent first-step backward-Euler analytical solutions check pressure at three interior positions and loaded-plate settlement. See [measured errors](report.json).
* The direct Green solver uses volume quadrature and the carried affine representation uses nodal samples. The tests cover one spatial plastic specimen and two linear first increments. General multidomain/3D direct Green solves, nonlinear 3D consolidation histories, direct-kernel mesh/time convergence, and a spatial SRM failure-factor search with refinement remain open. Formal phase qualification follows the [V3 policy](https://github.com/tak063495-prog/excel-2d-bem/blob/9fcaf7cb40c6ba2e6cc6e1fda94b5c0e6498bf5a/docs/elastoplastic_bem/P8_P19_VALIDATION_POLICY_V3.md).
