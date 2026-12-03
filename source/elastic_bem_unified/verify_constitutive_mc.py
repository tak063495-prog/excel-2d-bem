"""P3 exact-MC material points against independent principal active sets."""
from dataclasses import asdict
from datetime import datetime,timezone
from itertools import combinations,permutations
import copy
import json,hashlib,platform,subprocess,sys,time,traceback
from pathlib import Path
import numpy as np
import psutil
from scipy.optimize import brentq
from threadpoolctl import threadpool_limits,threadpool_info
from elasticbem.constitutive_mc import (MCParameters,PlasticState,ConstitutiveError,
                                        integrate,commit_trial,discard_trial,vector,tensor)

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P3'


def compliance(stress,p):
    return (1+p.nu)/p.E*stress-p.nu/p.E*np.trace(stress)*np.eye(3)


def oracle(trial,p):
    """Enumerate all 6 principal surfaces, independently of ordered branches."""
    s,Q=np.linalg.eigh(trial);s=s[::-1];Q=Q[:,::-1]
    mu=p.E/(2*(1+p.nu));lam=p.E*p.nu/((1+p.nu)*(1-2*p.nu))
    C=2*mu*np.eye(3)+lam*np.ones((3,3));normal=[];flow=[]
    for i,j in permutations(range(3),2):
        a=np.eye(3)[i]-np.eye(3)[j];b=np.eye(3)[i]+np.eye(3)[j]
        normal.append(a+np.sin(np.deg2rad(p.phi_deg))*b)
        flow.append(a+np.sin(np.deg2rad(p.psi_deg))*b)
    normal=np.array(normal);flow=np.array(flow);k=2*p.c*np.cos(np.deg2rad(p.phi_deg))
    scale=max(1.,p.c,np.max(abs(s)));tol=1e-9*scale
    candidates=[]
    if np.max(normal@s-k)<=1e-11*scale: return trial.copy()
    for count in [1,2,3]:
        for active in combinations(range(6),count):
            A=normal[list(active)];B=flow[list(active)];matrix=A@C@B.T
            if np.linalg.matrix_rank(matrix)<count: continue
            multipliers=np.linalg.solve(matrix,A@s-k)
            if np.min(multipliers)<-1e-12: continue
            returned=s-C@B.T@np.maximum(multipliers,0.)
            if np.max(normal@returned-k)>tol or np.any(np.diff(returned)>tol): continue
            candidates.append(returned)
    if not candidates: return None
    first=candidates[0]
    if any(np.linalg.norm(v-first)>1e-7*scale for v in candidates):
        raise AssertionError('Independent oracle has multiple stress returns.')
    return Q@np.diag(first)@Q.T


def oracle_plane_stress(epsilon,p,parent):
    """Independent scalar thickness root around the 3D active-set oracle."""
    template=np.zeros((3,3));template[:2,:2]=epsilon
    guess=parent.plastic_strain[2,2]-p.nu/(1-p.nu)*np.trace(epsilon-parent.plastic_strain[:2,:2])
    span=4*max(np.linalg.norm(epsilon),p.c/p.E,1e-3)
    def calculate(ezz):
        full=template.copy();full[2,2]=ezz
        return oracle(p.elastic.stress(full-parent.plastic_strain),p)
    previous=None
    for ezz in np.linspace(guess-span,guess+span,401):
        stress=calculate(ezz)
        if stress is None: continue
        value=stress[2,2]
        if abs(value)<1e-10: return stress,ezz
        if previous is not None and previous[1]*value<0:
            root=brentq(lambda z:calculate(z)[2,2],previous[0],ezz,xtol=1e-14,rtol=1e-14)
            return calculate(root),root
        previous=(ezz,value)
    raise AssertionError('Independent plane-stress thickness root not bracketed.')


def main():
    OUT.mkdir(parents=True,exist_ok=True);(OUT/'inputs').mkdir(exist_ok=True)
    cases=[];rng=np.random.default_rng(3014)
    def check(name,fn):
        start=time.perf_counter()
        try: entry=dict(test=name,status='PASS',detail=fn())
        except Exception: entry=dict(test=name,status='FAIL',traceback=traceback.format_exc())
        entry['seconds']=time.perf_counter()-start;cases.append(entry);print(json.dumps(entry),flush=True)
    def compare_trials(p,count=120):
        maximum=0.;branches={};refused=0
        inputs=[];diagnosed=[];rng_start=copy.deepcopy(rng.bit_generator.state)
        for i in range(count):
            A=rng.normal(size=(3,3));Q,_=np.linalg.qr(A)
            principal=np.sort(rng.uniform(-300,120,3))[::-1]
            trial=Q@np.diag(principal)@Q.T;epsilon=compliance(trial,p)
            reference=oracle(trial,p);parent=PlasticState();before=parent.fingerprint()
            try: result=integrate(epsilon,p,parent)
            except ConstitutiveError as failure:
                assert reference is None,(failure.code,principal,reference)
                assert parent.fingerprint()==before;refused+=1
                if len(diagnosed)<2: diagnosed.append(dict(trial_stress=trial.tolist(),total_strain=epsilon.tolist(),code=failure.code))
                continue
            assert reference is not None,principal
            error=float(np.linalg.norm(result.state.stress-reference)/max(np.linalg.norm(reference),1.))
            assert error<1e-8,(error,principal,result.report)
            maximum=max(maximum,error);branch=result.report['branch'];branches[branch]=branches.get(branch,0)+1
            assert max(result.report[k] for k in ['normalized_yield_violation','normalized_constitutive_residual','normalized_complementarity'])<1e-8
            assert parent.fingerprint()==before
            if i<6:inputs.append(dict(trial_stress=trial.tolist(),total_strain=epsilon.tolist()))
        path=OUT/'inputs'/f'phi{p.phi_deg}_psi{p.psi_deg}_c{p.c}.json'
        path.write_text(json.dumps(dict(parameters=asdict(p),seed=3014,rng_state_at_group_start=rng_start,
                                        examples=inputs,diagnosed_examples=diagnosed),indent=2),encoding='utf-8')
        return dict(trials=count,maximum_relative_stress_error=maximum,branches=branches,diagnosed_inadmissible=refused)
    def tangent_case(state,p,trial):
        if state=='three_dimensional': epsilon=compliance(trial,p)
        else: epsilon=np.array([[-.002,.008],[.008,-.008]])
        result=integrate(epsilon,p,state=state);size=6 if state=='three_dimensional' else 3
        maximum=0.
        for _ in range(8):
            direction=rng.normal(size=size);direction/=np.linalg.norm(direction)
            if size==6: delta=tensor(direction)
            else:delta=np.array([[direction[0],direction[2]],[direction[2],direction[1]]])
            step=2e-8
            plus=integrate(epsilon+step*delta,p,state=state)
            minus=integrate(epsilon-step*delta,p,state=state)
            if plus.report['branch']!=result.report['branch'] or minus.report['branch']!=result.report['branch']:
                raise AssertionError('Tangent fixture crosses a nonsmooth branch.')
            actual=(vector(plus.state.stress)-vector(minus.state.stress))/(2*step)
            if size==3:actual=actual[[0,1,3]]
            predicted=result.tangent@direction
            error=float(np.linalg.norm(actual-predicted)/max(np.linalg.norm(actual),p.E*1e-8))
            assert error<1e-5,(error,result.report)
            maximum=max(maximum,error)
        return dict(branch=result.report['branch'],maximum_directional_tangent_error=maximum)
    def triaxial(p,extension=False):
        confining=50.;s=np.sin(np.deg2rad(p.phi_deg));k=2*p.c*np.cos(np.deg2rad(p.phi_deg))
        if extension:
            q=(confining*(1-s)-k)/(1+s);stress=np.diag([-q,-confining,-confining]);pairs=[(0,1),(0,2)]
        else:
            q=(confining*(1+s)+k)/(1-s);stress=np.diag([-confining,-confining,-q]);pairs=[(0,2),(1,2)]
        dep=np.zeros(3)
        for i,j in pairs:
            dep[i]+=.0005*(1+np.sin(np.deg2rad(p.psi_deg)))
            dep[j]+=.0005*(-1+np.sin(np.deg2rad(p.psi_deg)))
        epsilon=compliance(stress,p)+np.diag(dep);result=integrate(epsilon,p)
        np.testing.assert_allclose(result.state.stress,stress,atol=1e-8,rtol=1e-9)
        return dict(axial_compression_kPa=q,branch=result.report['branch'])
    def rotation_case(p):
        trial=np.diag([-10.,-10.,-200.]);epsilon=compliance(trial,p);base=integrate(epsilon,p)
        maximum=0.
        for _ in range(20):
            Q,_=np.linalg.qr(rng.normal(size=(3,3)))
            result=integrate(Q@epsilon@Q.T,p)
            error=float(np.max(abs(result.state.stress-Q@base.state.stress@Q.T)))
            np.testing.assert_allclose(result.state.plastic_strain,Q@base.state.plastic_strain@Q.T,atol=1e-12)
            assert error<1e-8,error
            maximum=max(maximum,error)
        return dict(repeated_trial_principal_stress=True,maximum_stress_rotation_error_kPa=maximum)
    def plane_reference(p):
        maximum=0.;thickness=0.
        for epsilon in [np.diag([0.,-.01]),np.array([[-.002,.004],[.004,-.008]]),np.array([[1e-6,0],[0,-2e-6]])]:
            result=integrate(epsilon,p,state='plane_stress')
            reference,ezz=oracle_plane_stress(epsilon,p,PlasticState())
            error=float(np.max(abs(result.state.stress-reference)))
            assert error<1e-7 and abs(result.state.strain[2,2]-ezz)<1e-10,(error,ezz,result.report)
            assert abs(result.state.stress[2,2])<1e-8
            maximum=max(maximum,error);thickness=max(thickness,abs(ezz))
        return dict(maximum_stress_difference_kPa=maximum,maximum_thickness_strain=thickness)
    def lifecycle_case():
        p=MCParameters();parent=PlasticState();before=parent.fingerprint()
        epsilon=compliance(np.diag([-50.,-100.,-200.]),p)
        first=integrate(epsilon,p,parent)
        assert discard_trial(parent,first) is parent and parent.fingerprint()==before
        accepted=commit_trial(parent,first);saved=PlasticState.from_dict(json.loads(json.dumps(accepted.to_dict())))
        assert saved.fingerprint()==accepted.fingerprint()
        increment=np.diag([1e-5,0,-1e-5])
        a=integrate(epsilon+increment,p,accepted);b=integrate(epsilon+increment,p,saved)
        np.testing.assert_array_equal(a.state.stress,b.state.stress)
        np.testing.assert_array_equal(a.state.plastic_strain,b.state.plastic_strain)
        try: commit_trial(accepted,first)
        except ValueError:pass
        else:raise AssertionError('Stale trial accepted.')
        unloading=integrate(epsilon-np.diag([1e-4,0,-1e-4]),p,accepted)
        assert unloading.report['branch']=='elastic'
        np.testing.assert_array_equal(unloading.state.plastic_strain,accepted.plastic_strain)
        unloaded=commit_trial(accepted,unloading)
        reloaded=integrate(epsilon,p,unloaded)
        np.testing.assert_allclose(reloaded.state.stress,accepted.stress,atol=1e-10)
        np.testing.assert_array_equal(reloaded.state.plastic_strain,accepted.plastic_strain)
        try: accepted.plastic_strain[0,0]=1.
        except ValueError:pass
        else:raise AssertionError('Accepted history is mutable.')
        return 'discard/commit/versioned restart/unloading/stale-trial guards preserve accepted history'
    def nonsmooth_case():
        p=MCParameters(psi_deg=30.);scale=p.E;maximum=0.
        shear=np.zeros((3,3));shear[0,1]=shear[1,0]=1.
        q=(50*(1+.5)+p.intercept)/(1-.5)
        for stress in [np.diag([-50.,-100.,-q]),np.diag([-50.,-50.,-q]),p.c/np.tan(np.deg2rad(p.phi_deg))*np.eye(3)]:
            epsilon=compliance(stress,p);base=integrate(epsilon,p)
            np.testing.assert_allclose(base.state.stress,stress,atol=1e-12,rtol=0)
            for direction in [np.diag([1.,0.,-1.]),shear,np.eye(3),-np.eye(3)]:
                derivatives=[]
                for h in [1e-8,5e-9]:
                    result=integrate(epsilon+h*direction,p)
                    # The manufactured base stress is exact. Differencing a
                    # rounded elastic reconstruction at the apex injects its
                    # constant few-ulp offset divided by h into a zero derivative.
                    observed=vector(result.state.stress-stress)/h
                    predicted=result.tangent@vector(direction)
                    error=float(np.linalg.norm(observed-predicted)/max(np.linalg.norm(observed),scale*1e-6))
                    assert error<1e-5,(error,result.report)
                    maximum=max(maximum,error);derivatives.append(observed)
                assert np.linalg.norm(derivatives[1]-derivatives[0])/max(np.linalg.norm(derivatives[1]),scale*1e-6)<1e-5
        return dict(strain_step_sizes=[1e-8,5e-9],maximum_one_sided_directional_error=maximum)
    def plane_history_case():
        p=MCParameters(psi_deg=10.);maximum=0.
        for state in ['plane_strain','plane_stress']:
            parent=PlasticState()
            for factor in [1.,1.3,.7,1.5]:
                epsilon=factor*np.array([[-.002,.004],[.004,-.008]])
                result=integrate(epsilon,p,parent,state)
                if state=='plane_stress': reference,_=oracle_plane_stress(epsilon,p,parent)
                else:
                    full=np.zeros((3,3));full[:2,:2]=epsilon
                    reference=oracle(p.elastic.stress(full-parent.plastic_strain),p)
                assert reference is not None
                difference=float(np.max(abs(result.state.stress-reference)));assert difference<1e-7,difference
                maximum=max(maximum,difference)
                parent=PlasticState.from_dict(json.loads(json.dumps(commit_trial(parent,result).to_dict())))
        return dict(maximum_history_stress_difference_kPa=maximum)
    def special_cases():
        for psi in [10.,30.]:
            p=MCParameters(psi_deg=psi);trial=100*np.eye(3)
            result=integrate(compliance(trial,p),p)
            np.testing.assert_allclose(result.state.stress,p.c/np.tan(np.deg2rad(p.phi_deg))*np.eye(3),atol=1e-8)
            assert result.report['branch']=='apex'
        p=MCParameters(psi_deg=0.);parent=PlasticState();before=parent.fingerprint()
        try:integrate(compliance(100*np.eye(3),p),p,parent)
        except ConstitutiveError as failure:assert failure.code=='NO_ADMISSIBLE_RETURN'
        else:raise AssertionError('Isochoric flow removed hydrostatic tension.')
        assert parent.fingerprint()==before
        p=MCParameters(c=0.,phi_deg=0.,psi_deg=0.)
        result=integrate(compliance(np.diag([30.,-10.,-50.]),p),p)
        np.testing.assert_allclose(result.state.stress,-10*np.eye(3),atol=1e-9)
        result=integrate(np.array([[.001,.002],[.002,-.003]]),p,state='plane_stress')
        np.testing.assert_allclose(result.state.stress,0,atol=1e-8)
        assert abs(np.trace(result.state.plastic_strain))<1e-10
        p=MCParameters(phi_deg=0.,psi_deg=0.)
        trial=np.array([[0.,30.,0.],[30.,0.,0.],[0.,0.,0.]])
        result=integrate(compliance(trial,p),p)
        assert abs(result.state.stress[0,1]-p.c)<1e-9
        p=MCParameters();result=integrate(compliance(-100*np.eye(3),p),p)
        assert result.report['branch']=='elastic'
        np.testing.assert_array_equal(result.state.plastic_strain,0.)
        for psi in [10.,30.]:
            try:integrate(np.array([[.001,.002],[.002,-.003]]),MCParameters(c=0,psi_deg=psi),state='plane_stress')
            except ConstitutiveError as failure:assert failure.code=='NONUNIQUE_PLANE_STRESS'
            else:raise AssertionError('Nonunique zero-cohesion dilatant thickness history was silently selected.')
        for kw in [dict(c=-1),dict(phi_deg=90),dict(phi_deg=5,psi_deg=6),dict(tensile_strength=1)]:
            try: MCParameters(**kw)
            except ValueError:continue
            raise AssertionError(kw)
        return 'associated/nonassociated apex; psi=0 inadmissibility; zero-cohesion zero-friction plane stress; invalid/cutoff rejection'
    def close_root_case():
        p=MCParameters(phi_deg=0.)
        epsilon=compliance(np.diag([-89.999999988,-89.999999998,-110.]),p)
        base=integrate(epsilon,p);assert base.report['branch']=='face'
        gap=base.report['principal_trial'][0]-base.report['principal_trial'][1]
        direction=np.zeros((3,3));direction[0,1]=direction[1,0]=1.
        errors=[];steps=[]
        for relative_step in [.0005,.001]:
            h=gap/(2*p.elastic.mu)*relative_step;steps.append(h)
            plus=integrate(epsilon+h*direction,p);minus=integrate(epsilon-h*direction,p)
            assert plus.report['branch']==minus.report['branch']=='face'
            slope=(plus.state.stress[0,1]-minus.state.stress[0,1])/(2*h)
            error=float(abs(slope-base.tangent[3,3])/abs(slope));errors.append(error)
            assert error<1e-5,(slope,base.tangent[3,3],error)
        return dict(principal_gap_kPa=gap,step_sizes=steps,shear_tangent_kPa=base.tangent[3,3],relative_difference_errors=errors)
    def zero_strength_origin_case():
        for phi in [0.,5.,30.,60.]:
            p=MCParameters(c=0,phi_deg=phi,psi_deg=0)
            for base in [np.zeros((2,2)),np.array([[.001,.002],[.002,-.003]])]:
                result=integrate(base,p,state='plane_stress')
                np.testing.assert_array_equal(result.state.stress,0.)
                np.testing.assert_array_equal(result.tangent,0.)
                assert abs(np.trace(result.state.plastic_strain))<1e-12
                for direction in [np.eye(2),np.diag([1.,-1.]),np.array([[0.,1.],[1.,0.]])]:
                    plus=integrate(base+1e-7*direction,p,state='plane_stress')
                    minus=integrate(base-1e-7*direction,p,state='plane_stress')
                    np.testing.assert_array_equal((plus.state.stress-minus.state.stress)/(2e-7),0.)
        for psi in [10.,30.]:
            try: integrate(np.zeros((2,2)),MCParameters(c=0,psi_deg=psi),state='plane_stress')
            except ConstitutiveError as failure: assert failure.code=='NONUNIQUE_PLANE_STRESS'
            else:raise AssertionError('Dilatant zero-strength origin was declared unique.')
        return 'zero/nonzero strain, four friction angles, all in-plane directions and nonunique dilatant origin verified'
    with threadpool_limits(limits=1):
        for p in [MCParameters(),MCParameters(psi_deg=10.),MCParameters(psi_deg=30.),MCParameters(phi_deg=0.),MCParameters(c=0.)]:
            check(f'active-set oracle phi={p.phi_deg} psi={p.psi_deg} c={p.c}',lambda p=p:compare_trials(p))
        for psi in [0.,10.,30.]:
            p=MCParameters(psi_deg=psi)
            check(f'triaxial compression psi={psi}',lambda p=p:triaxial(p))
            check(f'triaxial extension psi={psi}',lambda p=p:triaxial(p,True))
            check(f'repeated-root rotations psi={psi}',lambda p=p:rotation_case(p))
        for branch,stress in [('face',[-50,-100,-200]),('edge_max',[-10,-20,-200]),('edge_min',[100,-100,-110])]:
            check('3D tangent '+branch,lambda s=stress:tangent_case('three_dimensional',MCParameters(),np.diag(s)))
        for state in ['plane_strain','plane_stress']:
            check(state+' tangent',lambda s=state:tangent_case(s,MCParameters(),None))
        for psi in [0.,10.,30.]:
            check(f'plane-stress independent thickness psi={psi}',lambda psi=psi:plane_reference(MCParameters(psi_deg=psi)))
        check('history lifecycle',lifecycle_case)
        check('one-sided nonsmooth derivatives',nonsmooth_case)
        check('close distinct principal roots tangent',close_root_case)
        check('zero-strength plane-stress origin and tangent',zero_strength_origin_case)
        check('plane-state history/restart against oracle',plane_history_case)
        check('hydrostatic/apex/degenerate cases and input guards',special_cases)
        pools=threadpool_info()
    report=dict(phase='P3',status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases,
                verified_at=datetime.now(timezone.utc).isoformat(),source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT/'elasticbem').glob('*.py'))},
                environment=dict(python=sys.version,platform=platform.platform(),blas=pools),
                process_peak_working_set_bytes=getattr(psutil.Process().memory_info(),'peak_wset',None))
    (OUT/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    return 0 if report['status']=='PASS' else 1


if __name__=='__main__':raise SystemExit(main())
