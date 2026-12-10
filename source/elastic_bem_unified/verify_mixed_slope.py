"""P8 mixed-slope geometry, full partitions and bonded-interface input audit."""
import copy,hashlib,json,os,subprocess,time,traceback
from pathlib import Path
from threadpoolctl import threadpool_limits
from elasticbem.slope_benchmarks import mixed_slope_model
from elasticbem.model import build
from elasticbem.adaptive_geometry import validate_polygon_partition,boundary_polygon
from elasticbem.plastic_support import SupportCell

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=Path(os.environ.get('P8_OUTPUT',str(REPO/'validation/elastoplastic/P8/regression')))/'mixed_slope'

def main():
    OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
    with threadpool_limits(1):
        try:
            manifest=json.loads((REPO/'docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'));model=mixed_slope_model(manifest)
            (OUT/'input.json').write_text(json.dumps(model,indent=2),encoding='utf-8',newline='\n');elastic=copy.deepcopy(model)
            for r in elastic['regions']:r['material']['model']='elastic'
            regions,pairs,paired=build(elastic);checks=[];ids=[]
            for r in regions:
                checks.append(validate_polygon_partition(boundary_polygon(r['mesh']),[SupportCell(s['vertices']) for s in r['spec']['plastic_support']]))
                ids.extend(s['id'] for s in r['spec']['plastic_support'])
            assert abs(sum(c['area'] for c in checks)-158.)<1e-10 and len(ids)==len(set(ids)) and len(pairs)>0
            assert model['regions'][1]['material']['E']==2*model['regions'][0]['material']['E']
            assert sum(c['area']*r['mat'].gamma for c,r in zip(checks,regions))==3160.
            report=dict(status='PASS',partitions=checks,interface_field_pairs=len(pairs),body_weight=3160.,scope='Input geometry/partition/interface audit only; no equilibrium or Fs conclusion')
        except Exception:report=dict(status='FAIL',traceback=traceback.format_exc())
    report.update(seconds=time.perf_counter()-start,source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),source_hashes={str(p.relative_to(REPO)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')})
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n');print(json.dumps({k:v for k,v in report.items() if k!='source_hashes'}),flush=True)
    return int(report['status']!='PASS')
if __name__=='__main__':raise SystemExit(main())
