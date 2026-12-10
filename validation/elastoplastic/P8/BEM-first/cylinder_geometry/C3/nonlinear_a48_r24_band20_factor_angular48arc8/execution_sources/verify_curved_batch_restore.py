"""Recertify an archived nonlinear root using independently checked batches."""
from cylinder_geometry_audit import OUT
from relocate_case3 import read,write,solver_provenance
from curved_cylinder_trial import CurvedProblem


class AuditedProblem(CurvedProblem):
    def certify(self,state):
        checks=super().certify(state);self.restored_checks=checks;return checks


def main():
    folder=OUT/'C3/nonlinear_a16_r8';model=read(folder/'input.json');raw=read(folder/'frames.json')['frames'][-1]
    problem=AuditedProblem(model,actual_batch=True);state=problem.restore(raw)
    assert state.fingerprint()==raw['fingerprint']
    write(OUT/'C3/batched_restore_regression.json',dict(status='PASS',original_fingerprint=raw['fingerprint'],
        original_checks=read(folder/'physical.json')[-1],fresh_checks=problem.restored_checks,
        scope='Final archived plastic equilibrium, same input/state and strict gates; new actual source quadrature and boundary batching.'))
    write(OUT/'C3/batched_restore_provenance.json',solver_provenance(__file__))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
