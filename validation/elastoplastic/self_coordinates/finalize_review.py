"""Collect the completed self-coordinate repair and its post-regression review."""
import hashlib,json,subprocess
from datetime import datetime,timezone
from pathlib import Path
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2]
FREEZE='80e0a6be9cc18eaf19969f7bd4855730bc14d24f'


def read(name):return json.loads((HERE/name).read_text(encoding='utf-8'))


def canonical(values):return {k.replace('\\','/'):v for k,v in values.items()}


def main():
    paths=subprocess.check_output(['git','ls-tree','-r','--name-only',FREEZE,'--','source/elastic_bem_unified/elasticbem'],cwd=REPO,text=True).splitlines()
    expected={name:hashlib.sha256(subprocess.check_output(['git','show',f'{FREEZE}:{name}'],cwd=REPO).replace(b'\r\n',b'\n')).hexdigest() for name in paths if name.endswith('.py')}
    reports={name:read(name) for name in ['report.json','baseline/report.json','source/report.json','coupling2d/report.json','coupling3d/report.json',
          'baseline/verify_gravity/report.json','source/verify_source_fmm/source_actions_report.json',
          'coupling2d/verify_fmm_coupling/report2d.json','coupling3d/verify_fmm_coupling/report3d.json']}
    for name,value in reports.items():
        assert value['status']=='PASS',name
        if 'source_sha256_lf' in value:assert canonical(value['source_sha256_lf'])==expected,('source provenance',name)
        for row in value.get('cases',value.get('tests',[])):assert row['status']=='PASS',(name,row)
    assert len(reports['report.json']['cases'])==6
    assert len(reports['baseline/verify_gravity/report.json']['cases'])==18
    assert len(reports['source/verify_source_fmm/source_actions_report.json']['cases'])==22
    assert len(reports['coupling2d/verify_fmm_coupling/report2d.json']['cases'])==7
    assert len(reports['coupling3d/verify_fmm_coupling/report3d.json']['cases'])==1
    subset=reports['report.json']['cases'][4]['detail'];assert subset['reordered_subset_relative_error']<1e-12
    topics=[
      'exact degree<=2 Taylor identity, 2D/3D coefficient order and physical coordinate units',
      'local fallback triggered only by mapped own collisions; healthy arithmetic retained',
      'regular own Gauss placeholders fully overwritten; non-own coincidences still raise',
      'known boundary field/natural parameter ownership including reordered subsets and duplicate handling',
      'Kelvin singular guard, self-DE exclusion and all quadrature/nonlinear/force thresholds unchanged',
      'gravity 1/2 displacement vs1 gradient and 2D log/area correction preserved',
      'rigid correction, own displacement subtraction, force signs and local plastic -P unchanged',
      'same committed numerical files throughout final regression, earlier candidates excluded'
    ]
    current={}
    for name,digest in expected.items():
        raw=(REPO/name).read_bytes();normalized=raw.replace(b'\r\n',b'\n')
        assert hashlib.sha256(normalized).hexdigest()==digest,name
        compile(normalized,str(REPO/name),'exec')
        current[name]=dict(canonical_lf_sha256=digest,working_raw_sha256=hashlib.sha256(raw).hexdigest())
    review=dict(status='PASS',reviewed_at=datetime.now(timezone.utc).isoformat(),numerical_freeze=FREEZE,
                order='final regressions completed, then source review and evidence/provenance recheck',
                topics=[dict(topic=t,status='PASS') for t in topics],unresolved_findings=[],source_hashes=current)
    (HERE/'final_static_review.json').write_text(json.dumps(review,indent=2),encoding='utf-8',newline='\n')
    phase=dict(status='PASS',scope='short self-coordinate and known boundary gravity followup; P8 benchmark gate is not complete',
               numerical_freeze=FREEZE,named_groups=58,
               groups=dict(targeted=6,existing_baseline_scripts=4,independent_gravity=18,source_actions=22,coupling2d=7,independent_volume_coupling3d=1),
               post_regression_static_review='final_static_review.json',source_sha256_lf=expected,
               reports={name:hashlib.sha256((HERE/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for name in reports})
    (HERE/'phase_report.json').write_text(json.dumps(phase,indent=2),encoding='utf-8',newline='\n')
    print(json.dumps(dict(status='PASS',groups=58,compiled_modules=len(current),unresolved_review_findings=0)))


if __name__=='__main__':main()
