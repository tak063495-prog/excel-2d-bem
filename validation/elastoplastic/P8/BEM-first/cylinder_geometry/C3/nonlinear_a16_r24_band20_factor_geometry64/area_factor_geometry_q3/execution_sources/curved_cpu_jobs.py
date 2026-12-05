"""Count leaf cylinder computations, including spawned boundary workers."""
import os
import psutil


MARKERS=('curved_factor_studies.py','curved_area_l2.py','postprocess_curved_cylinder.py','curved_parallel_boundary.py')


def inventory():
    processes=list(psutil.process_iter(['pid','ppid','name']))
    parents={p.info['ppid'] for p in processes};python={p.pid:p for p in processes if (p.info['name'] or '').lower().startswith('python')}
    commands={}
    def command(pid):
        if pid not in commands:
            try:commands[pid]=' '.join(python[pid].cmdline())
            except (KeyError,psutil.Error):commands[pid]=''
        return commands[pid]
    result=[]
    for pid,p in python.items():
        if pid in parents or 'resource_tracker' in command(pid):continue
        chain=[];current=pid
        while current in python and current not in chain:
            chain.append(current)
            if any(s in command(current) for s in MARKERS):
                # Include all Python ancestors for ownership, not just the
                # first matching audit parent.
                ancestor=python[current].info['ppid']
                while ancestor in python and ancestor not in chain:
                    chain.append(ancestor);ancestor=python[ancestor].info['ppid']
                result.append((pid,chain));break
            current=python[current].info['ppid']
    return result


def counts():
    jobs=inventory();pid=os.getpid()
    return len(jobs),sum(leaf!=pid and pid in chain for leaf,chain in jobs)
