"""Run only missing cylinder audits, retaining all completed and failed evidence."""
import argparse
import concurrent.futures
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path
from relocate_case3 import HERE,read,write,digest
from cylinder_geometry_audit import OUT


BASE='nonlinear_a16_r24_band20_fixed_boundary_arc4'
R20='nonlinear_a16_r20_band16_fixed_boundary_arc4'
R28='nonlinear_a16_r28_band24_fixed_boundary_arc4'
G16='nonlinear_a16_r24_band20_fixed_boundary_arc16'
A32='nonlinear_a32_r24_band20_factor_angular32'
A48='nonlinear_a48_r24_band20_factor_angular48'
G32='nonlinear_a16_r24_band20_factor_geometry32'
G64='nonlinear_a16_r24_band20_factor_geometry64'
SAMPLES=HERE.parent.parent/'acceptance_v3/cylinder'


def tasks():
    result=[dict(kind='point',name=n) for n in (BASE,R28,A48,G64)]
    groups=[(BASE,'radial',[4]),(R20,'radial',[3]),(R28,'radial',[2,4]),
        (BASE,'angular',[3]),(A32,'angular',[3]),(A48,'angular',[2,3,4]),
        (G16,'geometry',[2,4]),(G32,'geometry',[3]),(G64,'geometry',[2,3,4])]
    for name,family,orders in groups:
        result.extend(dict(kind='area',name=name,family=family,order=q) for q in orders)
    return result


def ready(task,source):
    dest=OUT/'C3'/task['name']
    if not (dest/'report.json').exists():
        other=source/task['name']
        if not (other/'report.json').exists():return False
        try:report=read(other/'report.json')
        except json.JSONDecodeError:return False
        if report['status']!='ACCEPTED_PATH':raise RuntimeError('Unaccepted native cylinder trial: '+task['name'])
        if dest.exists():raise FileExistsError('Incomplete destination retained: '+str(dest))
        shutil.copytree(other,dest)
    assert read(dest/'report.json')['status']=='ACCEPTED_PATH'
    if not (dest/'independent_work_recount.json').exists():
        subprocess.run([sys.executable,str(HERE/'recount_curved_work.py'),'--folder','C3/'+task['name']],check=True)
    return True


def execute(task):
    folder=OUT/'C3'/task['name'];key=task['name']+'_'+task['kind']
    if task['kind']=='point':
        if (folder/'independent_recount.json').exists():return dict(task=task,status='SAVED')
        args=[sys.executable,str(HERE/'postprocess_curved_cylinder.py'),'--folder','C3/'+task['name']]
    else:
        sample=SAMPLES/f"curved_factor_{task['family']}_q{task['order']}.json"
        label=f"area_factor_{task['family']}_q{task['order']}";key+='_'+label
        if (folder/label/'report.json').exists():return dict(task=task,status='SAVED')
        args=[sys.executable,str(HERE/'curved_area_l2.py'),'--folder','C3/'+task['name'],
            '--sample-file',str(sample),'--label',label,'--pressure-batch']
    log=HERE.parents[3]/('.git-cylinder-queue-'+key+'.log')
    with log.open('w',encoding='utf-8') as output:
        run=subprocess.run(args,stdout=output,stderr=subprocess.STDOUT)
    if run.returncode:raise RuntimeError(str(log)+' exit='+str(run.returncode))
    return dict(task=task,status='COMPLETE',log=str(log),log_hash=digest(log))


def main(source,jobs,timeout):
    pending=tasks();active={};complete=[];failures=[];start=time.monotonic()
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        while pending or active:
            for future in list(active):
                if not future.done():continue
                task=active.pop(future)
                try:
                    result=future.result();complete.append(result);print(json.dumps(result),flush=True)
                except Exception as exc:
                    failures.append(dict(task=task,error=str(exc)));print('FAILED',task,str(exc),flush=True)
            for task in list(pending):
                if len(active)>=jobs:break
                try:available=ready(task,source)
                except Exception as exc:
                    pending.remove(task);failures.append(dict(task=task,error=str(exc)));continue
                if available:
                    pending.remove(task);active[pool.submit(execute,task)]=task;print('START',task,flush=True)
            state=dict(status='RUNNING' if pending or active else ('FAIL' if failures else 'COMPLETE'),
                completed=complete,failures=failures,pending=pending,active=list(active.values()),seconds=time.monotonic()-start)
            write(SAMPLES/'curved_pipeline_progress.json',state)
            if state['seconds']>timeout*3600:raise TimeoutError('Audit queue deadline reached; running artifacts retained.')
            if pending or active:time.sleep(5)
    if failures:raise RuntimeError('Cylinder audit queue has failed tasks; inspect preserved logs.')


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--source',type=Path,required=True);parser.add_argument('--jobs',type=int,default=2);parser.add_argument('--timeout-hours',type=float,default=6.);args=parser.parse_args()
    if not 1<=args.jobs<=4:raise ValueError('Use one to four audit workers.')
    main(args.source,args.jobs,args.timeout_hours)
