"""P8 exact serial/process parity for map assembly and fresh point certificates."""
import copy,hashlib,json,os,subprocess,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.benchmark_problem import BenchmarkProblem
from elasticbem.parallel_benchmark import ParallelBenchmarkProblem,parallel_fields
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.srm_monitor import audit_srm_path
from elasticbem.adaptive_support import AdaptiveConfig
from elasticbem import fields
from verify_elastoplastic import affine_model,mixed_model


ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1]
OUT=Path(os.environ.get('P8_OUTPUT',str(REPO/'validation/elastoplastic/P8/regression')))/'parallel'


from elasticbem.benchmarks import polygon_boundary
from elasticbem.benchmark_boundary import support_aligned_boundary

def column(cohesion):
    poly=[[0,0],[1,0],[1,1],[0,1]]
    bc=[dict(type=['u','u'],values=[0.,0.]),dict(type=['u','t'],values=[0.,0.]),dict(type=['t','t'],values=[0.,0.]),dict(type=['u','t'],values=[0.,0.])]
    v,e,b=polygon_boundary(poly,bc,10.)
    model=dict(dimension=2,state='plane_strain',gravity_direction=[0.,-1.],regions=[dict(name='constrained_column',vertices=v,elements=e,element_order=2,boundary_conditions=b,
               material=dict(E=30000.,nu=.3,gamma=20.,model='mohr_coulomb',c=cohesion,phi_deg=0.,psi_deg=0.),plastic_support=[dict(vertices=poly,id='column')])],nonlinear=dict(method='reduced_lu'))
    return support_aligned_boundary(model,.25,1.)


def compare_problem(state):
    model,_=affine_model(2,state);model['nonlinear']=dict(method='reduced_lu')
    model['regions'][0]['plastic_support']=[dict(vertices=[[a,b],[a+.5,b],[a+.5,b+.5],[a,b+.5]]) for a in [0.,.5] for b in [0.,.5]]
    serial=BenchmarkProblem(model);parallel_model=copy.deepcopy(model);parallel_model['nonlinear']['point_workers']=4;parallel=ParallelBenchmarkProblem(parallel_model)
    maps=[]
    for name in ['A','L','Q','R','b','known_strain','S']:
        assert getattr(serial,name).tobytes()==getattr(parallel,name).tobytes(),name;maps.append(name)
    left=serial.initial_state();right=parallel.initial_state();fingerprints=[]
    for f in [.5,1.,.6]:
        t=serial.trial(f,left);left=serial.commit(left,t);v=parallel.trial(f,right);right=parallel.commit(right,v)
        assert left.fingerprint()==right.fingerprint();fingerprints.append(left.fingerprint())
        for name in ['boundary_residual','constitutive_stress_residual','local_state_residual','relative_force_imbalance']:
            assert t.report[name]==v.report[name],(name,t.report[name],v.report[name])
    return dict(maps_byte_equal=maps,accepted_fingerprints_equal=fingerprints,cells=parallel.m,workers=4)


def compare_3d_fields():
    model,epsilon=affine_model(3,'three_dimensional');model['regions'][0]['material']['model']='elastic';model['regions'][0].pop('plastic_support')
    from elasticbem.model import build
    regions,_,_=build(model);r=regions[0];mesh=r['mesh'];u=mesh.x@epsilon.T;expected_stress=r['mat'].stress(epsilon);t=mesh.normal@expected_stress.T
    query=np.array([[.2,.3,.4],[.6,.4,.3],[.7,.6,.2],[.3,.7,.8]])
    a=fields(query,mesh,r['mat'],u,t);b=parallel_fields(query,4,mesh,r['mat'],u,t)
    np.testing.assert_allclose(a[0],query@epsilon.T,atol=1e-9,rtol=1e-8)
    np.testing.assert_allclose(a[1],np.broadcast_to(expected_stress,a[1].shape),atol=1e-6,rtol=1e-8)
    assert a[0].tobytes()==b[0].tobytes() and a[1].tobytes()==b[1].tobytes()
    numerical=lambda reports:[{k:v for k,v in r.items() if k!='seconds'} for r in reports]
    assert numerical(a[2])==numerical(b[2])
    return dict(points=len(query),workers=4,fields_byte_equal=True,numerical_and_decision_reports_identical=True,timing_excluded_from_equality=True)


def compare_srm_monitor():
    model=column(2.);model['nonlinear']['point_workers']=1;a=StrengthReduction(model,.5)
    model=copy.deepcopy(model);model['nonlinear']['point_workers']=4;b=StrengthReduction(model,.5)
    aa=a.initial_state();bb=b.initial_state()
    for kind,f in [('gravity',.5),('gravity',1.),('strength',1.)]:
        aa,ra=a.advance(kind,f,aa);bb,rb=b.advance(kind,f,bb);assert ra['converged'] and rb['converged'];assert aa.fingerprint()==bb.fingerprint()
    ra=audit_srm_path(a,aa,AdaptiveConfig(audit_samples=4));rb=audit_srm_path(b,bb,AdaptiveConfig(audit_samples=4))
    assert ra==rb
    assert ra['status']=='SPATIAL_GATE_UNMET'
    # Checkpoints are numerical-model identities, independent of worker count.
    assert b.restore(aa.to_dict()).fingerprint()==aa.fingerprint()
    return dict(accepted_histories_identical=True,complete_monitor_report_identical=True,worker_count_restart=True)


def main():
    OUT.mkdir(parents=True,exist_ok=True);rows=[];start=time.perf_counter()
    with threadpool_limits(1):
        for name,fn in [('plane_strain_four_points',lambda:compare_problem('plane_strain')),('plane_stress_four_points',lambda:compare_problem('plane_stress')),('independent_3d_point_fields',compare_3d_fields),('SRM_monitor_restart',compare_srm_monitor)]:
            try:row=dict(test=name,status='PASS',detail=fn())
            except Exception:row=dict(test=name,status='FAIL',traceback=traceback.format_exc())
            rows.append(row);print(json.dumps(row),flush=True)
    result=dict(status='PASS' if all(r['status']=='PASS' for r in rows) else 'FAIL',tests=rows,seconds=time.perf_counter()-start,
                source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')})
    (OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n')
    return int(result['status']!='PASS')

if __name__=='__main__':raise SystemExit(main())
