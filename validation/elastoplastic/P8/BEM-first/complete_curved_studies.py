"""Run only missing cylinder audits, retaining all completed and failed evidence."""
import argparse
import concurrent.futures
import json
import psutil
import shutil
import subprocess
import sys
import time
from pathlib import Path
from relocate_case3 import HERE,read,write,digest
from cylinder_geometry_audit import OUT
from curved_cpu_jobs import counts


BASE='nonlinear_a16_r24_band20_fixed_boundary_arc4'
R20='nonlinear_a16_r20_band16_fixed_boundary_arc4'
R28='nonlinear_a16_r28_band24_fixed_boundary_arc4'
G16='nonlinear_a16_r24_band20_fixed_boundary_arc16'
ABASE='nonlinear_a16_r24_band20_fixed_boundary_arc8'
A32='nonlinear_a32_r24_band20_factor_angular32arc8'
A48='nonlinear_a48_r24_band20_factor_angular48arc8'
G32='nonlinear_a16_r24_band20_factor_geometry32'
G64='nonlinear_a16_r24_band20_factor_geometry64'
SAMPLES=HERE.parent.parent/'acceptance_v3/cylinder'


def angular_names():
    path=SAMPLES/'curved_angular_active_plan.json'
    names=read(path)['levels'] if path.exists() else [ABASE,A32,A48]
    if not isinstance(names,list) or len(names)!=3 or any(not isinstance(n,str) or not n.isidentifier() or not n.startswith('nonlinear_') for n in names) or len(set(names))!=3:
        raise ValueError('Three plain cylinder trial names required.')
    return names


def tasks():
    abase,a32,a48=angular_names()
    result=[dict(kind='point',name=n) for n in (BASE,abase,R28,a48,G64)]
    groups=[(BASE,'radial',[4]),(R20,'radial',[3]),(R28,'radial',[2,4]),
        (abase,'angular',[3]),(a32,'angular',[3]),(a48,'angular',[2,3,4]),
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
    report=dest/('independent_recount.json' if task['kind']=='point' else f"area_factor_{task['family']}_q{task['order']}/report.json")
    if not report.exists():
        for process in psutil.process_iter(['cmdline']):
            words=process.info['cmdline'] or [];command=' '.join(words)
            if task['name'] not in command:continue
            if task['kind']=='point' and 'postprocess_curved_cylinder.py' in command:return False
            label=f"area_factor_{task.get('family')}_q{task.get('order')}"
            if task['kind']=='area' and 'curved_area_l2.py' in command and label in words:return False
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


def main(source,jobs,timeout,slots):
    pending=[];active={};complete=[];failures=[];start=time.monotonic()
    key=lambda task:json.dumps(task,sort_keys=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        while True:
            for future in list(active):
                if not future.done():continue
                task=active.pop(future)
                try:
                    result=future.result();complete.append(result);print(json.dumps(result),flush=True)
                except Exception as exc:
                    failures.append(dict(task=task,error=str(exc)));print('FAILED',task,str(exc),flush=True)
            desired=tasks();wanted={key(t) for t in desired}
            pending=[t for t in pending if key(t) in wanted]
            known={key(t) for t in pending+list(active.values())+[v['task'] for v in complete+failures]}
            pending.extend(t for t in desired if key(t) not in known)
            slots_available=max(0,slots-counts()[0])
            for task in list(pending):
                if len(active)>=jobs or slots_available<=0:break
                try:is_ready=ready(task,source)
                except Exception as exc:
                    pending.remove(task);failures.append(dict(task=task,error=str(exc)));continue
                if is_ready:
                    pending.remove(task);active[pool.submit(execute,task)]=task;print('START',task,flush=True)
                    slots_available-=1
            relevant_failures=[v for v in failures if key(v['task']) in wanted]
            state=dict(status='RUNNING' if pending or active else ('FAIL' if relevant_failures else 'COMPLETE'),
                completed=complete,failures=failures,pending=pending,active=list(active.values()),seconds=time.monotonic()-start)
            write(SAMPLES/'curved_pipeline_progress.json',state)
            if state['seconds']>timeout*3600:raise TimeoutError('Audit queue deadline reached; running artifacts retained.')
            if pending or active:time.sleep(5)
            else:break
    if relevant_failures:raise RuntimeError('Cylinder audit queue has failed tasks; inspect preserved logs.')


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--source',type=Path,required=True);parser.add_argument('--jobs',type=int,default=2);parser.add_argument('--global-slots',type=int,default=8);parser.add_argument('--timeout-hours',type=float,default=6.);args=parser.parse_args()
    if not 1<=args.jobs<=8 or not 1<=args.global_slots<=8:raise ValueError('Use one to eight bounded audit workers.')
    main(args.source,args.jobs,args.timeout_hours,args.global_slots)
