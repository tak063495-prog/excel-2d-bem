# Archived initial failure

These two files match the exact hashes in
`../../probes/independent_radial_FE/initial_residual_merit_failure.json`.
They used a residual-norm merit function and stopped at p=10 kPa.
They are archival sources, not the validated reference path.

To reproduce in isolation, place them at the original
`validation/elastoplastic/P8/reference` paths in a separate checkout.
The validated reference uses the associated incremental potential and
retains the same 1e-12 root tolerance. No collapse is inferred from the
initial failure.
