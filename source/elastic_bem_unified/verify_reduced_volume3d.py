"""P5 targeted 3D nonsymmetric reduction using independent volume fixed maps.

Only this reference subclass uses volume integration. Final physical checks
still evaluate the production surface sources, independently of those maps.
"""
import copy,hashlib,json,platform,subprocess,sys,time,traceback
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
import psutil
from threadpoolctl import threadpool_limits,threadpool_info
from elasticbem.elastoplastic import DenseElastoplasticProblem
from elasticbem.elastic_elimination import ReducedElastoplasticProblem
from verify_elastoplastic import affine_model,volume_operators
from verify_elastic_elimination import relative

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1]
OUT=REPO/'validation/elastoplastic/P5/independent_volume3d'

class VolumeReference(DenseElastoplasticProblem):
    def _assemble_sources(self):
        self.Q=np.zeros((self.n,self.np));self.R=np.zeros((self.ne,self.np))
        self.Q,self.R,statistics=volume_operators(self)
        self.volume_diagnostics={k:v for k,v in statistics.items() if k not in ('Q_relative_difference','R_relative_difference')}

def run():
    model,_=affine_model(3,'three_dimensional')
    model['regions'][0]['material'].update(phi_deg=25.,psi_deg=10.)
    model['load_steps']=[.25,.75,.35]
    (OUT/'input.json').write_text(json.dumps(model,indent=2),encoding='utf-8')
    full=VolumeReference(model);expected=[];parent=full.initial_state();reference_steps=[]
    for factor in model['load_steps']:
        trial=full.trial(factor,parent);parent=full.commit(parent,trial)
        expected.append(parent);reference_steps.append(trial.report)
    reduced_model=copy.deepcopy(model);reduced_model['nonlinear']=dict(method='reduced_matrix_free')
    reduced=ReducedElastoplasticProblem(reduced_model,fixed_sources=full)
    parent=reduced.initial_state();steps=[];maximum=dict(boundary=0.,stress=0.,plastic_strain=0.)
    for factor,ref in zip(model['load_steps'],expected):
        before=parent.fingerprint();trial=reduced.trial(factor,parent);assert parent.fingerprint()==before
        parent=reduced.commit(parent,trial);steps.append(trial.report)
        maximum['boundary']=max(maximum['boundary'],relative(parent.boundary_unknown,ref.boundary_unknown))
        for actual,reference in zip(parent.plastic_states,ref.plastic_states):
            maximum['stress']=max(maximum['stress'],relative(actual.stress,reference.stress,1.))
            maximum['plastic_strain']=max(maximum['plastic_strain'],relative(actual.plastic_strain,reference.plastic_strain))
        assert max(maximum.values())<1e-6,maximum
    p=reduced.plastic_vector(parent.plastic_states);rng=np.random.default_rng(839)
    v=rng.normal(size=reduced.np);v/=np.linalg.norm(v);h=2e-7
    residual,_,_,J=reduced.reduced_residual(p,.85,parent,1e-13,True)
    fd=(reduced.reduced_residual(p+h*v,.85,parent)[0]-reduced.reduced_residual(p-h*v,.85,parent)[0])/(2*h)
    tangent_error=relative(J@v,fd,1e-8);assert tangent_error<1e-5,tangent_error
    return dict(source_maps='independent direct volume moments; certified with production surface fields',
                volume_reference=full.volume_diagnostics,reference_steps=reference_steps,reduced_steps=steps,
                maximum_relative_difference=maximum,tangent_directional_relative_error=tangent_error,
                phi_deg=25.,psi_deg=10.,elastic_factorizations=reduced.factorizations)

def main():
    OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
    with threadpool_limits(1):
        try:row=dict(status='PASS',detail=run())
        except Exception:row=dict(status='FAIL',traceback=traceback.format_exc())
        pools=threadpool_info()
    result=dict(phase='P5 independent volume-map nonassociated 3D regression',**row,seconds=time.perf_counter()-start,
                verified_at=datetime.now(timezone.utc).isoformat(),source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')},
                environment=dict(python=sys.version,platform=platform.platform(),blas=pools),peak_rss_bytes=getattr(psutil.Process().memory_info(),'peak_wset',None))
    (OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(row),flush=True)
    return int(result['status']!='PASS')

if __name__=='__main__':raise SystemExit(main())
