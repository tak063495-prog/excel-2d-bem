"""P8 audit of the independent fixed-slope P2 triangular discretization."""
import hashlib,json,os,subprocess,sys,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];sys.path.insert(0,str(REPO/'validation/elastoplastic/P8/reference'))
from slope_fem import SlopeFEM
OUT=Path(os.environ.get('P8_OUTPUT',str(REPO/'validation/elastoplastic/P8/regression')))/'slope_reference'

def run():
    manifest=json.loads((REPO/'docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'));material=dict(manifest['material'],c=20.,phi_deg=5.);p=SlopeFEM(material,2.);parent=p.initial()
    eps=np.array([[1e-5,3e-6],[3e-6,-2e-5]]);u=(p.x@eps.T).ravel();r,tr,K=p.evaluate(u,1.,0.,parent,True);E=material['E'];nu=material['nu'];lam=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu));sigma=lam*np.trace(eps)*np.eye(2)+2*mu*eps
    energy=.5*float(u@r);exact=.5*p.area*float(np.sum(sigma*eps));assert abs(energy-exact)<1e-10*exact
    maximum_strain_error=max(float(np.max(abs(t.state.strain[:2,:2]-eps))) for t in tr);assert maximum_strain_error<1e-12
    plastic=(p.x@np.array([[-.002,.006],[.006,-.002]]).T).ravel();r,tr,K=p.evaluate(plastic,1.,0.,parent,True);v=np.random.default_rng(3498).normal(size=p.n);v/=np.linalg.norm(v);h=1e-7
    fd=(p.evaluate(plastic+h*v,1.,0.,parent)[0]-p.evaluate(plastic-h*v,1.,0.,parent)[0])/(2*h);error=float(np.linalg.norm(fd-K@v)/np.linalg.norm(fd));assert error<1e-5
    assert abs(p.area-158.)<1e-12 and abs(-sum(p.body[1::2])-3160.)<1e-9
    return dict(area=p.area,body_weight=-float(sum(p.body[1::2])),DOF=p.n,material_points=p.m,energy=energy,exact_energy=exact,maximum_affine_strain_error=maximum_strain_error,nonlinear_tangent_relative_error=error,scope='Independent geometry/load/weak assembly; exact MC local law is shared and separately validated in P3. No Fs conclusion.')

def main():
    OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
    with threadpool_limits(1):
        try:report=dict(status='PASS',detail=run())
        except Exception:report=dict(status='FAIL',traceback=traceback.format_exc())
    code=REPO/'validation/elastoplastic/P8/reference/slope_fem.py';report.update(seconds=time.perf_counter()-start,source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),reference_LF_sha256=hashlib.sha256(code.read_bytes().replace(b'\r\n',b'\n')).hexdigest())
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n');print(json.dumps(report),flush=True)
    return int(report['status']!='PASS')
if __name__=='__main__':raise SystemExit(main())
