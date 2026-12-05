"""Compare a bounded arc trial and fixed F on the same Case3 accepted parent."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

from threadpoolctl import threadpool_limits

REPO=Path(__file__).resolve().parents[6]
sys.path.insert(0,str(REPO/"source/elastic_bem_unified"))
from elasticbem.elastoplastic import NonlinearError
from elasticbem.strength_reduction import StrengthReduction
from pseudo_arclength import arc_trial


def run(args):
    args.out.mkdir(parents=True,exist_ok=False)
    start=time.monotonic()
    model=json.loads((args.parent/"input.json").read_text())
    archive=json.loads((args.parent/"accepted.json").read_text())
    report=dict(Fs=None,status="ASSEMBLING",attempts=[],
                input_hashes={n:hashlib.sha256((args.parent/n).read_bytes()).hexdigest()
                              for n in ("input.json","accepted.json")})

    def save():
        report["seconds"]=time.monotonic()-start
        (args.out/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    save()
    solver=StrengthReduction(model,archive["frames"][0]["strength_factor"])
    report["status"]="RESTORING"
    save()
    parent=solver.restore(archive)
    fingerprint=parent.fingerprint()
    report.update(status="TRIALS",restored_frames=len(parent.frames),parent_fingerprint=fingerprint,
                  archived_F=parent.current.strength_factor)
    save()
    for step in (args.step,args.step/2,args.step/4):
        try:
            trial=arc_trial(solver,parent,step)
        except NonlinearError as exc:
            assert parent.fingerprint()==fingerprint
            detail={key:value for key,value in exc.report.items() if key!="candidate"}
            report["attempts"].append(dict(step=step,status=exc.code,detail=detail))
            save()
            print(step,exc.code,flush=True)
            if exc.code=="ARC_TURNING_CANDIDATE":
                (args.out/"turning_candidate.json").write_text(json.dumps(exc.report["candidate"])+"\n")
                break
            continue
        assert parent.fingerprint()==fingerprint
        actual=solver.commit(parent,trial)
        (args.out/"accepted.json").write_text(json.dumps(actual.to_dict())+"\n")
        report["attempts"].append(dict(step=step,status="ACCEPTED",detail=trial.report))
        save()
        F=actual.current.strength_factor
        try:
            fixed=solver.trial_strength(F,parent)
        except NonlinearError as exc:
            report["fixed_F"]=dict(code=exc.code,detail=exc.report)
        else:
            import numpy as np
            arc=actual.current.coupled
            ref=fixed.candidate.current.coupled
            errors=[np.linalg.norm(arc.boundary_unknown-ref.boundary_unknown)/max(1e-12,np.linalg.norm(ref.boundary_unknown))]
            for a,b in zip(arc.plastic_states,ref.plastic_states):
                errors.append(np.linalg.norm(a.stress-b.stress)/max(1.,np.linalg.norm(b.stress)))
            report["fixed_F"]=dict(code="ACCEPTED",max_relative_boundary_or_stress_difference=float(max(errors)),
                                   detail=fixed.report["physical_checks"])
        assert parent.fingerprint()==fingerprint
        break
    report["status"]="TRIALS_COMPLETE"
    save()


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("parent",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--step",type=float,default=.08)
    with threadpool_limits(1):
        run(parser.parse_args())
