"""Existing plastic root recertified with fresh batched pressure corrections."""
from cylinder_geometry_audit import OUT
from relocate_case3 import read,write,solver_provenance,digest,HERE
from verify_curved_batch_restore import AuditedProblem


def main():
    folder=OUT/'C3/nonlinear_a16_r24_band20_fixed_boundary_arc4'
    raw=read(folder/'frames.json')['frames'][-1]
    problem=AuditedProblem(read(folder/'input.json'),actual_batch=True,pressure_batch=True)
    state=problem.restore(raw);assert state.fingerprint()==raw['fingerprint']
    write(OUT/'C3/pressure_batch_restore_regression.json',dict(status='PASS',fingerprint=raw['fingerprint'],
        original_checks=read(folder/'physical.json')[-1],fresh_checks=problem.restored_checks,
        source_hashes={name:digest(HERE/name) for name in ('curved_cylinder_trial.py','curved_pressure_batch.py')},
        scope='Same accepted nonlinear state, fresh pressure correction in RHS, strain and independent field certification; strict defaults maintained.'))
    write(OUT/'C3/pressure_batch_restore_provenance.json',solver_provenance(__file__))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
