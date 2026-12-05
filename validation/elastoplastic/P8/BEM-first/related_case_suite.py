"""Related-flow controls with psi equal to the frame's reduced friction angle."""
from contextlib import contextmanager
from dataclasses import replace
import hashlib
import time
import numpy as np
from localization_diagnostics import HERE,OUT,read,write
from elasticbem.strength_reduction import StrengthReduction


class RelatedDiagnostic(StrengthReduction):
    def __init__(self,model,F):
        super().__init__(model,F)
        self.signature=hashlib.sha256((self.signature+':diagnostic_related_reduced_phi_v1').encode()).hexdigest()
    @contextmanager
    def _strength(self,factor):
        old=self.problem.bindings
        try:
            bindings=[]
            for k,cell,mat in self._base_bindings:
                phi=float(np.rad2deg(np.arctan(np.tan(np.deg2rad(mat.phi_deg))/factor)))
                bindings.append((k,cell,replace(mat,c=mat.c/factor,phi_deg=phi,psi_deg=phi)))
            self.problem.bindings=bindings
            yield self.problem
        finally:self.problem.bindings=old


def run(case):
    base=HERE/f'refinement/Case{case}-corrected-L5'
    model=read(base/'input.json');model['diagnostic_flow']='associated_reduced_phi'
    reference=read(base/'accepted.json')['frames']
    out=OUT/f'L2/related_Case{case}';out.mkdir(parents=True,exist_ok=False);write(out/'input.json',model)
    start=time.perf_counter();solver=RelatedDiagnostic(model,reference[0]['strength_factor']);a=solver.initial_state();reports=[];failure=None
    for target in reference[1:]:
        F=target['strength_factor'];g=target['coupled']['factors'][-1];before=a.fingerprint()
        try:
            trial=solver.trial_gravity(g,a) if g>a.current.coupled.factor else solver.trial_strength(F,a)
            a=solver.commit(a,trial);reports.append(trial.report);write(out/'accepted.json',a.to_dict())
            write(out/'physical.json',reports);print(case,g,F,'ACCEPTED',flush=True)
        except Exception as exc:
            assert before==a.fingerprint();failure=dict(gravity=g,F=F,code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),parent_preserved=True);break
    write(out/'report.json',dict(status='ACCEPTED_PATH' if failure is None else 'UNDETERMINED',failure=failure,
          accepted=len(reports),seconds=time.perf_counter()-start,Fs=None,material='psi equals reduced phi per frame'))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):
        for case in (1,2,4):run(case)
