"""P8 near-boundary map regression: failed old columns, affine and fresh fields."""
import hashlib,importlib.util,json,pickle,subprocess,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.meshes import Mesh
from elasticbem.material import Material
from elasticbem.interior_maps import BoundaryStrainMap
from elasticbem.plastic_support import SupportCell
from elasticbem.precision import fields,QuadraturePolicy
from elasticbem.elastoplastic import _elastic_strain

REPO=Path(__file__).resolve().parents[2]
ROOT=REPO/'validation/elastoplastic/P8'
OUT=ROOT/'regression/boundary_map_roundoff'


def run():
    fixture=ROOT/'cylinder_radial_refine9_aligned_coef1e-7/input.json'
    model=json.loads(fixture.read_text(encoding='utf-8'));r=model['regions'][0]
    mesh=Mesh(r['vertices'],r['elements'],2,2,model['integration']);mat=Material(E=30000.,nu=.3,dimension=2,state='plane_strain')
    snapshot=ROOT/'reference/legacy_interior_map_2574355.py'
    spec=importlib.util.spec_from_file_location('elasticbem._legacy_p8_map',snapshot);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    points=[];maps=[];rows=[]
    for i in [0,9,18,36,72,108,135]:
        item=r['plastic_support'][i];x=np.asarray(item.get('history_point',SupportCell(item['vertices'],'cylinder').center));points.append(x)
        row=dict(cell=i,point=x.tolist())
        try:
            old=module.BoundaryStrainMap([x],mesh,mat,mesh.scale,30000.);row['baseline']='PASS'
        except RuntimeError as exc:old=None;row['baseline']=str(exc)
        mapping=BoundaryStrainMap([x],mesh,mat,mesh.scale,30000.);maps.append(mapping)
        if old is not None:
            for name in ['U','T','body']:assert np.array_equal(getattr(mapping,name),getattr(old,name)),name
        methods=sorted(set(e['method'] for e in mapping.reports[0]['elements']))
        row.update(candidate='PASS',methods=methods,legacy_byte_equal=old is not None)
        rows.append(row)
    assert any(r['baseline']!='PASS' for r in rows) and any('de_relative' in r['methods'] for r in rows)
    strain=np.array([[1e-5,3e-6],[3e-6,-2e-5]]);stress=mat.stress(strain);u=mesh.x@strain.T;t=mesh.normal@stress[:2,:2].T
    expected=np.array([strain[0,0],strain[1,1],strain[0,1]])
    affine=max(float(np.max(abs(m.apply(u,t)-expected))) for m in maps);assert affine<1e-12,affine
    rng=np.random.default_rng(9348);u=rng.normal(size=mesh.x.shape)*.001;t=rng.normal(size=mesh.x.shape)*100
    _,reference,reports=fields(points,mesh,mat,u,t,QuadraturePolicy(stress_tol=1e-7,displacement_tol=1e-10,max_points=2000000))
    assert all(q['converged'] for q in reports)
    expected=_elastic_strain(reference,mat);expected=expected[:,[0,1,0],[0,1,1]]
    actual=np.array([m.apply(u,t) for m in maps]);difference=float(np.linalg.norm(actual-expected)/np.linalg.norm(expected));assert difference<1e-8,difference
    try:BoundaryStrainMap([points[0]],mesh,mat,mesh.scale,30000.,stress_tol=1e-12)
    except RuntimeError as exc:
        assert hasattr(exc,'report') and exc.report['maximum_column_stress_change_kPa']>exc.report['tolerance_kPa']
        assert pickle.loads(pickle.dumps(exc)).report==exc.report
        strict_failure=exc.report
    else:raise AssertionError('Unattainable column tolerance should remain a failure.')
    return dict(points=rows,affine_strain_maximum_error=affine,fresh_field_relative_strain_difference=difference,
                stricter_unmet_tolerance=strict_failure,fixture_LF_sha256=hashlib.sha256(fixture.read_bytes().replace(b'\r\n',b'\n')).hexdigest(),
                baseline_LF_sha256=hashlib.sha256(snapshot.read_bytes()).hexdigest(),
                scope='Element-local separation and accurate reduction only after old 2D quadrature fails; no physical tolerance changes; no P8 phase pass')


def main():
    OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
    with threadpool_limits(1):
        try:result=dict(status='PASS',detail=run())
        except Exception:result=dict(status='FAIL',traceback=traceback.format_exc())
    source=REPO/'source/elastic_bem_unified/elasticbem/interior_maps.py'
    result.update(seconds=time.perf_counter()-start,source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),source_LF_sha256=hashlib.sha256(source.read_bytes().replace(b'\r\n',b'\n')).hexdigest())
    (OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n');print(json.dumps(result),flush=True)
    return int(result['status']!='PASS')


if __name__=='__main__':raise SystemExit(main())
