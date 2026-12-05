"""Independent histories at oversampled points, weighted SVD source projection.

Every point retains its own exact MC update. A projected source must still
pass fresh all-point stress certification before any step is committed.
"""
import argparse
import numpy as np
from localization_diagnostics import HERE,OUT,read,write
from elasticbem.adaptive_problem import AdaptiveProblem
from elasticbem.polynomial_problem import PolynomialBenchmarkProblem
from elasticbem.polynomial_state import PolynomialPatch,triangle_rule


class OversampledPatch(PolynomialPatch):
    def __init__(self,cell,degree,ratio):
        if type(ratio) is not int or ratio not in (1,2,3):raise ValueError('Oversampling ratio must be 1, 2 or 3.')
        super().__init__(cell,degree)
        if degree==0 or ratio==1:return
        oldV=self._monomials((self.points-cell.center)@self.inverse_frame.T)
        cartesian=self.coefficient_map@oldV
        bary,weights=triangle_rule(degree)
        offsets=[-.025,.025] if ratio==2 else [-.025,0.,.025]
        samples=np.concatenate([bary+np.array([v,-v,0.]) for v in offsets])
        assert np.all(samples>0.)
        self.points=samples@cell.vertices
        self.weights=np.tile(weights,ratio)*cell.measure/ratio
        V=self._monomials((self.points-cell.center)@self.inverse_frame.T)
        scaled=V*np.sqrt(self.weights[:,None]/cell.measure)
        rhs=np.diag(np.sqrt(self.weights/cell.measure))
        fit,_,rank,singular=np.linalg.lstsq(scaled,rhs,rcond=None)
        if rank!=len(self.exponents):raise ValueError('Oversampled projection has deficient rank.')
        self.coefficient_map=cartesian@fit;self.condition=float(singular[0]/singular[-1])
        for v in (self.points,self.weights,self.coefficient_map):v.setflags(write=False)


class OversampledProblem(PolynomialBenchmarkProblem):
    def __init__(self,model,ratio):
        if model.get('dimension')!=2 or model.get('state','plane_strain')!='plane_strain':
            raise ValueError('Oversampled prototype requires 2D plane strain.')
        self.ratio=ratio
        super().__init__(model)
    def _support_cells(self,r,supports):
        cells=AdaptiveProblem._support_cells(self,r,[dict(s,degree=0) for s in supports]);locations=[]
        k=next(i for i,v in enumerate(self.regions) if v is r)
        for spec,cell in zip(supports,cells):
            patch=OversampledPatch(cell,spec.get('degree',0),self.ratio)
            start=len(self.bindings)+len(locations);ids=list(range(start,start+len(patch.points)))
            self.polynomial_groups.append((k,patch,ids));locations.extend(patch.locations())
        return locations


def verify():
    from elasticbem.plastic_support import SupportCell
    cell=SupportCell([[0.,0.],[1.,0.],[0.,1.]])
    rows=[]
    for degree in (1,2):
        for ratio in (1,2,3):
            patch=OversampledPatch(cell,degree,ratio)
            expected=np.arange(len(patch.exponents)*9,dtype=float).reshape(len(patch.exponents),3,3)/100
            expected=(expected+expected.transpose(0,2,1))/2
            xy=patch.points-cell.center
            values=sum(np.prod(xy**np.array(e),axis=1)[:,None,None]*c for e,c in zip(patch.exponents,expected))
            actual=patch.polynomial(values)
            np.testing.assert_allclose(actual.evaluate(patch.points),values,rtol=1e-11,atol=1e-12)
            assert abs(sum(patch.weights)-cell.measure)<1e-14
            rows.append(dict(degree=degree,ratio=ratio,points=len(patch.points),coefficients=len(patch.exponents),condition=patch.condition))
    write(OUT/'L4/projection_regression.json',dict(status='PASS',rows=rows))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    parser=argparse.ArgumentParser();parser.add_argument('--ratio',type=int,choices=[1,2,3]);parser.add_argument('--coefficient',action='store_true');args=parser.parse_args()
    with threadpool_limits(1):
        verify()
        if args.ratio:
            import time
            from run_localization_controls import archived_path
            model=read(HERE/'refinement/Case3-trained-linear/input.json')
            m=model['regions'][0]['material'];m['c']/=.7;m['phi_deg']=float(np.rad2deg(np.arctan(np.tan(np.deg2rad(m['phi_deg']))/.7)))
            model['nonlinear'].update(point_workers=1,source_coefficient_stress_atol=1e-8)
            suffix='-coefficients' if args.coefficient else ''
            out=OUT/f'L4/Case3-ratio{args.ratio}{suffix}'
            out.mkdir(parents=True,exist_ok=False);write(out/'input.json',model)
            from oversampled_coefficients import CoefficientProblem
            constructor=CoefficientProblem if args.coefficient else OversampledProblem
            start=time.perf_counter();p=constructor(model,args.ratio);a=p.initial_state();states=[a];reports=[];failure=None
            for g in (.1,.25,.5,.75,1.):
                before=a.fingerprint()
                try:
                    t=p.trial(g,a);a=p.commit(a,t);states.append(a);reports.append(t.report)
                    write(out/'accepted.json',archived_path(p.signature,states));print(args.ratio,g,'ACCEPTED',flush=True)
                except Exception as exc:
                    assert before==a.fingerprint();failure=dict(code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),error=str(exc),gravity=g,parent_preserved=True);break
            write(out/'report.json',dict(status='ACCEPTED_PATH' if failure is None else 'UNDETERMINED',failure=failure,
                approximation=p.approximation_report(),accepted=len(reports),physical=reports,seconds=time.perf_counter()-start,
                source_polynomial_coefficients=sum(len(patch.exponents)*4 for _,patch,_ in p.polynomial_groups),Fs=None))
