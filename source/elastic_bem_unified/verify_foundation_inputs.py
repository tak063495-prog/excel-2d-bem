"""P8 circular foundation closed geometry and independent FEM patch audit."""
import hashlib,json,os,subprocess,sys,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.foundation_benchmarks import circular_footing_fixture
from elasticbem import Mesh
from elasticbem.gravity import measure
from elasticbem.plastic_support import SupportCell,validate_supports
ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];sys.path.insert(0,str(REPO/'validation/elastoplastic/P8/reference'))
from linear_tetra import affine_patch_test
OUT=Path(os.environ.get('P8_OUTPUT',str(REPO/'validation/elastoplastic/P8/regression')))/'foundation_inputs'

def run():
    rows=[]
    for level in [0,1]:
        model,reference=circular_footing_fixture(boundary_refinements=level);r=model['regions'][0];mesh=Mesh(r['vertices'],r['elements'],3,2,model['integration']);cells=[SupportCell(s['vertices']) for s in r['plastic_support']];validate_supports(cells)
        expected=4*.5*8**2*np.sin(np.pi/8)*4
        assert abs(measure(mesh)-expected)<1e-10 and abs(sum(c.measure for c in cells)-expected)<1e-10
        s,w=mesh.regular_rule(16);punch=sum(float(w@mesh.geometry(e,s)[1]) for e in reference['punch_elements']);assert abs(punch-2*np.sin(np.pi/8))<1e-12
        rows.append(dict(refinement=level,boundary_faces=mesh.ne,DOF=mesh.x.size,tetrahedra=len(cells),volume=measure(mesh),punch_area=punch))
    return dict(geometry=rows,independent_affine_FE_patch=affine_patch_test(),scope='Closed geometry, exact coverage and independent FE formulation only; no foundation equilibrium/Fs pass')

def main():
    OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
    with threadpool_limits(1):
        try:report=dict(status='PASS',detail=run())
        except Exception:report=dict(status='FAIL',traceback=traceback.format_exc())
    report.update(seconds=time.perf_counter()-start,source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),source_hashes={str(p.relative_to(REPO)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')})
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n');print(json.dumps({k:v for k,v in report.items() if k!='source_hashes'}),flush=True)
    return int(report['status']!='PASS')
if __name__=='__main__':raise SystemExit(main())
