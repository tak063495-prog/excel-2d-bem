"""Targeted regression for input-guard findings after the P2 numerical run."""
import hashlib
import json
from pathlib import Path
import subprocess
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem import Material
from elasticbem.plastic_support import SupportCell, PolynomialStress
from elasticbem.plastic_integrals import source_fields, source_displacement

ROOT=Path(__file__).resolve().parent; REPO=ROOT.parents[1]


def main():
    tests=[]
    for d in [2,3]:
        try: SupportCell(np.empty((0,d)))
        except ValueError: tests.append(f'empty {d}D support rejected before indexing')
        else: raise AssertionError('Empty support accepted.')
    cell=SupportCell([[0,0],[1,0],[1,1],[0,1]])
    p=PolynomialStress(cell.center,{(0,0):np.eye(3)})
    mat=Material(dimension=2)
    for function in [source_fields,source_displacement]:
        for budget in [np.nan,np.inf,0,-1,1.5,True]:
            try: function([[.25,.375]],cell,p,mat,max_points=budget)
            except ValueError: tests.append(function.__name__+' rejects '+str(budget))
            else: raise AssertionError((function.__name__,budget))
    with threadpool_limits(limits=1):
        cube=SupportCell([[a,b,c] for a in [0,1] for b in [0,1] for c in [0,1]])
        mat=Material(dimension=3)
        q=10.; p=PolynomialStress(cube.center,{(0,0,0):q*np.eye(3)})
        result=source_fields([cube.center],cube,p,mat)
        # At a cube's center cubic symmetry makes the hydrostatic-source
        # gradient isotropic. div(u)=q/(lambda+2mu) fixes its trace.
        expected=q/(3*(mat.lam+2*mat.mu))*np.eye(3)
        np.testing.assert_allclose(result.gradient[0],expected,atol=1e-13,rtol=1e-9)
        np.testing.assert_allclose(result.stress[0],mat.stress(expected)-q*np.eye(3),atol=1e-8)
        tests.append('valid 3D hydrostatic self source agrees with symmetry/trace solution')
    report=dict(status='PASS',tests=tests,
                source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT/'elasticbem').glob('*.py'))},
                scope='input guards only changed after the complete 40-case P2 run; numerical integrands unchanged')
    (REPO/'validation/elastoplastic/P2/input_guard_regression.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print('PASS',len(tests),flush=True)


if __name__=='__main__': main()
