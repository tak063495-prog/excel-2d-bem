"""Collect actual numerical P7 gates; final static review remains separate."""
import hashlib,json,subprocess
from pathlib import Path

HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2]
NUMERICAL='f693036'


def walk(value):
    if isinstance(value,dict):
        yield value
        for v in value.values():yield from walk(v)
    elif isinstance(value,list):
        for v in value:yield from walk(v)


def run():
    names=['source_actions_report.json','coupling/report2d.json','coupling/report3d.json',
           'performance_report.json','compatibility/report.json']
    reports={name:json.loads((HERE/name).read_text(encoding='utf-8')) for name in names}
    expected_counts=[22,7,1,16,7]
    groups=[]
    for (name,report),count in zip(reports.items(),expected_counts):
        assert report['status']=='PASS',(name,report['status'])
        cases=report.get('cases',report.get('tests'))
        assert len(cases)==count and all(c['status']=='PASS' for c in cases),name
        groups.append(dict(report=name,groups=count,sha256=hashlib.sha256((HERE/name).read_bytes()).hexdigest()))
    paths=subprocess.check_output(['git','ls-tree','-r','--name-only',NUMERICAL,'--','source/elastic_bem_unified/elasticbem'],cwd=REPO,text=True).splitlines()
    hashes={name:hashlib.sha256(subprocess.check_output(['git','show',f'{NUMERICAL}:{name}'],cwd=REPO).replace(b'\r\n',b'\n')).hexdigest() for name in paths if name.endswith('.py')}
    for name in ['source_actions_report.json','coupling/report2d.json','coupling/report3d.json','compatibility/report.json']:
        observed={k.replace('\\','/'):v for k,v in reports[name]['source_sha256_lf'].items()}
        assert observed==hashes,('Executed module mismatch',name)
    # Performance used unchanged frozen modules in every isolated child. Its
    # launcher reports the actual input, full accepted states and every check.
    # The completed measurement's freeze is linked to the same committed files.
    performance=reports['performance_report.json']['cases'];levels=set();fractions=set();far=0
    timing=[];peak=dict(dense=0.,fmm=0.)
    for case in performance:
        detail=case['detail'];levels.add(detail['level']);fractions.add(detail['target_plastic_fraction'])
        repetitions=detail['repetitions'];assert len(repetitions)==4
        assert [r['warmup'] for r in repetitions]==[True,False,False,False]
        for row in repetitions:
            assert max(row['errors'].values())<1e-6
            assert abs(row['fmm']['actual_yielded_volume_fraction']-detail['target_plastic_fraction'])<1e-10
            for backend in ('dense','fmm'):
                assert 'isolated' in row[backend]['peak_scope']
                assert row[backend]['process_wall_seconds']>0 and row[backend]['process_peak_RSS_MB']>0
                peak[backend]=max(peak[backend],row[backend]['process_peak_RSS_MB'])
            for sources in row['fmm']['sources']:far=max(far,sources['u']['far_pairs'],sources['strain']['far_pairs'])
        timing.append(dict(level=detail['level'],plastic_fraction=detail['target_plastic_fraction'],
                           dense_median_seconds=detail['median_dense_seconds'],fmm_median_seconds=detail['median_fmm_seconds'],
                           dense_over_fmm_ratio=detail['dense_over_fmm_speed_ratio']))
    assert levels=={1,2,3,4} and fractions=={.01,.05,.2,1.} and far>0,(levels,fractions,far)
    fields=['boundary_residual','constitutive_stress_residual','local_state_residual','relative_force_imbalance']
    maximum={k:0. for k in fields};physical=0
    for report in reports.values():
        for row in walk(report):
            if all(k in row for k in fields):
                physical+=1
                for k in fields:
                    maximum[k]=max(maximum[k],row[k]);assert row[k]<=(1e-7 if k=='relative_force_imbalance' else 1e-8),(k,row[k])
    arrays=0
    for row in walk(reports['source_actions_report.json']):
        if 'file' in row and 'sha256' in row:
            path=REPO/row['file'];assert path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest()==row['sha256'];arrays+=1
    assert arrays==19,arrays
    return dict(status='PASS',scope='numerical gates only; post-regression static review is a separate required gate',
                numerical_implementation_commit=subprocess.check_output(['git','rev-parse',NUMERICAL],cwd=REPO,text=True).strip(),
                groups=groups,total_named_groups=sum(g['groups'] for g in groups),
                source_sha256_lf=hashes,accepted_physical_check_records=physical,maximum_physical_residuals=maximum,
                saved_action_array_archives=arrays,maximum_coupled_source_far_pairs=far,
                performance=timing,maximum_isolated_process_peak_RSS_MB=peak,automatic_selection=False,
                environment=json.loads((HERE/'environment.json').read_text(encoding='utf-8')))


if __name__=='__main__':
    result=run();(HERE/'numerical_gate.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n')
    print(json.dumps(dict(status=result['status'],groups=result['total_named_groups'],physical=result['maximum_physical_residuals'])))
