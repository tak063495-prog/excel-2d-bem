"""Continuous P1 source control on conforming, region-separated triangles."""
import hashlib
import numpy as np
from oversampled_coefficients import CoefficientProblem
from localization_diagnostics import OUT,write


class ContinuousP1Problem(CoefficientProblem):
    def __init__(self,model,ratio):
        super().__init__(model,ratio)
        if any(patch.degree!=1 for _,patch,_ in self.polynomial_groups):
            raise ValueError('Continuous trial requires all-triangular P1 sources.')
        vertices={}
        for region,patch,_ in self.polynomial_groups:
            for v in patch.cell.vertices:
                key=(region,tuple(v))
                if key not in vertices:vertices[key]=len(vertices)
        # Hanging vertices require additional constraints and are rejected here.
        for (region,point) in vertices:
            point=np.asarray(point)
            for k,patch,_ in self.polynomial_groups:
                if k!=region:continue
                for a,b in zip(patch.cell.vertices,np.roll(patch.cell.vertices,-1,axis=0)):
                    t=(point-a)@(b-a)/np.sum((b-a)**2)
                    if 1e-10<t<1-1e-10 and np.linalg.norm(point-a-t*(b-a))<1e-10*patch.cell.scale:
                        raise ValueError('Continuous trial requires a conforming triangle partition.')
        transform=np.zeros((self.evaluation.shape[1],4*len(vertices)));cursor=0
        bary=np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]])
        for region,patch,_ in self.polynomial_groups:
            for j,v in enumerate(patch.cell.vertices):
                column=4*vertices[(region,tuple(v))]
                for i in range(3):transform[cursor+i*4:cursor+(i+1)*4,column:column+4]=bary[i,j]*np.eye(4)
            cursor+=12
        self.evaluation=self.evaluation@transform
        self.coefficient_strain=self.S@self.evaluation
        self.coefficient_boundary=self.Zp@self.evaluation
        self.signature=hashlib.sha256((self.signature+':continuous_p1_vertices_v1').encode()).hexdigest()


def verify():
    from multiplier_trial import manufactured_model
    results=[]
    for ratio in (1,2,3):
        model=manufactured_model(1);model['nonlinear']['partition_source_fallback']=True
        p=ContinuousP1Problem(model,ratio);reference=CoefficientProblem(model,ratio)
        a=p.initial_state();b=reference.initial_state();rows=[]
        try:p.trial(.5,b)
        except ValueError:pass
        else:raise AssertionError('A discontinuous history passed the continuous-space identity guard.')
        for g in (.5,1.,.5):
            ta=p.trial(g,a);tb=reference.trial(g,b);a=p.commit(a,ta);b=reference.commit(b,tb)
            for x,y in zip(a.plastic_states,b.plastic_states):np.testing.assert_allclose(x.stress,y.stress,rtol=1e-6,atol=1e-7)
            rows.append(dict(continuous=ta.report,discontinuous=tb.report))
        results.append(dict(ratio=ratio,states=p.m,continuous_coefficients=p.evaluation.shape[1],discontinuous_coefficients=reference.evaluation.shape[1],path=rows))
    write(OUT/'L4/continuous_source_regression.json',dict(status='PASS',same_state_count_comparisons=results,
          scope='Conforming triangular P1 controls; material regions own separate vertex unknowns. Hanging-node constraints remain unsupported.'))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):verify()
