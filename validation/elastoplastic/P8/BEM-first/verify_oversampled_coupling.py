"""Full BEM loading/unloading comparison for representable plastic sources."""
import numpy as np
from threadpoolctl import threadpool_limits
from localization_diagnostics import OUT,write
from multiplier_trial import manufactured_model
from oversampled_coefficients import CoefficientProblem


def main():
    rows=[];reference=None
    for ratio in (1,2,3):
        model=manufactured_model(1);model['nonlinear']['partition_source_fallback']=True
        p=CoefficientProblem(model,ratio);a=p.initial_state();path=[];stress=[]
        for g in (.5,1.,.5):
            t=p.trial(g,a);a=p.commit(a,t);path.append(t.report)
            sigma=np.stack([s.stress for s in a.plastic_states])
            np.testing.assert_allclose(sigma,np.repeat(sigma[:1],len(sigma),axis=0),atol=1e-7,rtol=1e-6)
            stress.append(sigma[0])
        if reference is None:reference=stress
        else:np.testing.assert_allclose(stress,reference,atol=1e-7,rtol=1e-6)
        rows.append(dict(ratio=ratio,states=p.m,coefficients=sum(4*len(patch.exponents) for _,patch,_ in p.polynomial_groups),path=path))
    write(OUT/'L4/coefficient_coupling_regression.json',dict(status='PASS',uniform_plastic_source_loading_unloading=rows))


if __name__=='__main__':
    with threadpool_limits(1):main()
