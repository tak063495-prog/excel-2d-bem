"""P8 support alignment and independent SRM monitor regression."""
import copy,hashlib,json,os,subprocess,sys,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.benchmarks import polygon_boundary,slope_case
from elasticbem.benchmark_boundary import support_aligned_boundary
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.srm_monitor import audit_srm_path
from elasticbem.adaptive_support import AdaptiveConfig
from elasticbem import Mesh
from elasticbem.gravity import measure

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1]
OUT=Path(os.environ.get('P8_OUTPUT',str(REPO/'validation/elastoplastic/P8/regression')))/'spatial';OUT.mkdir(parents=True,exist_ok=True)

def column(cohesion):
    poly=[[0,0],[1,0],[1,1],[0,1]]
    bc=[dict(type=['u','u'],values=[0.,0.]),dict(type=['u','t'],values=[0.,0.]),dict(type=['t','t'],values=[0.,0.]),dict(type=['u','t'],values=[0.,0.])]
    v,e,b=polygon_boundary(poly,bc,10.)
    model=dict(dimension=2,state='plane_strain',gravity_direction=[0.,-1.],regions=[dict(name='constrained_column',vertices=v,elements=e,element_order=2,boundary_conditions=b,
               material=dict(E=30000.,nu=.3,gamma=20.,model='mohr_coulomb',c=cohesion,phi_deg=0.,psi_deg=0.),plastic_support=[dict(vertices=poly,id='column')])],nonlinear=dict(method='reduced_lu'))
    return support_aligned_boundary(model,.25,1.)

def check_alignment():
    manifest=json.loads((REPO/'docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'))
    base=slope_case(manifest,'Case3',boundary_h=1000.,support_h=4.);before=json.dumps(base,sort_keys=True)
    refined=support_aligned_boundary(base,1.,3.);assert json.dumps(base,sort_keys=True)==before
    a=base['regions'][0];r=refined['regions'][0];assert a['plastic_support']==r['plastic_support'] and a['material']==r['material']
    mesh=Mesh(r['vertices'],r['elements'],2,2);assert abs(measure(mesh)-158.)<1e-10
    assert max(mesh.element_length)<=1.+1e-12
    ends=np.array(r['vertices'])[np.array(r['elements'])[:,0]];vertices=np.array(manifest['vertices']);matched=0
    for support in r['plastic_support']:
        for point in np.array(support['vertices']):
            on_boundary=False
            for p,q in zip(vertices,np.roll(vertices,-1,axis=0)):
                t=np.dot(point-p,q-p)/np.dot(q-p,q-p)
                on_boundary|=bool(0<=t<=1 and np.linalg.norm(point-p-t*(q-p))<1e-10)
            if on_boundary:assert np.min(np.linalg.norm(ends-point,axis=1))<1e-10;matched+=1
    for bc in r['boundary_conditions']:
        e=bc['elements'][0];x=mesh.geometry(e,np.array([[0.]]))[0][0];found=[]
        for i,(p,q) in enumerate(zip(vertices,np.roll(vertices,-1,axis=0))):
            t=np.dot(x-p,q-p)/np.dot(q-p,q-p)
            if 0<t<1 and np.linalg.norm(x-p-t*(q-p))<1e-10:found.append(i)
        assert len(found)==1;edge=manifest['edges'][found[0]];assert bc['type']==edge['type'] and bc['values']==edge['values']
    bad=copy.deepcopy(base);bad['regions'][0]['boundary_conditions'][0]['values']=[[0.,0.]]*3
    try:support_aligned_boundary(bad,1.)
    except ValueError:pass
    else:raise AssertionError('Nodal BC interpolation must be explicitly rejected.')
    try:polygon_boundary([[0,0],[1,0],[0,1]],[dict(type=['u','u'],values=[[0.,0.]]*3)]*3,1.)
    except ValueError:pass
    else:raise AssertionError('Generic benchmark edge nodal BCs must be explicitly rejected.')
    return dict(DOF=mesh.x.size,matched_support_boundary_vertices=matched,area=measure(mesh),all_child_BCs_match_original_edges=True)

def check_monitor(cohesion):
    model=column(cohesion);solver=StrengthReduction(model,.5);state=solver.initial_state()
    for kind,f in [('gravity',.25),('gravity',.5),('gravity',1.),('strength',1.),('strength',2.)]:
        state,report=solver.advance(kind,f,state);assert report['converged'],report
    before=state.fingerprint();bindings=solver.problem.bindings
    report=audit_srm_path(solver,state,AdaptiveConfig(audit_samples=4));assert report['complete_history_audited']
    assert state.fingerprint()==before and solver.problem.bindings is bindings
    assert report['converged']==(cohesion==100.),report
    if cohesion==100.:assert report['maximum_constitutive_path_residual']<1e-8
    else:
        early=audit_srm_path(solver,state,AdaptiveConfig(audit_samples=4),stop_on_violation=True)
        assert not early['converged'] and not early['complete_history_audited']
    (OUT/f'column_c{cohesion}_audit.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n')
    return {k:v for k,v in report.items() if k not in ('last_fields','replayed_frames','cell_indicators')}

rows=[];start=time.perf_counter()
with threadpool_limits(1):
    for name,fn in [('aligned_nonconvex_BCs',check_alignment),('elastic_column_monitor',lambda:check_monitor(100.)),('plastic_collocation_miss_detected',lambda:check_monitor(2.))]:
        try:row=dict(test=name,status='PASS',detail=fn())
        except Exception:row=dict(test=name,status='FAIL',traceback=traceback.format_exc())
        rows.append(row);print(json.dumps(row),flush=True)
result=dict(status='PASS' if all(r['status']=='PASS' for r in rows) else 'FAIL',tests=rows,seconds=time.perf_counter()-start,
            source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
            source_hashes={str(p.relative_to(REPO)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')})
(OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n')
raise SystemExit(result['status']!='PASS')
