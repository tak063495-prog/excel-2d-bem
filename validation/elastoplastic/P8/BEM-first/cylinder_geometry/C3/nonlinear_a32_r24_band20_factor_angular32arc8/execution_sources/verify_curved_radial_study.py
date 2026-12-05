"""Fixed-boundary radial histories, cumulative work, and resumed-prefix audit."""
import hashlib
import numpy as np
from cylinder_geometry_audit import OUT
from relocate_case3 import read,write,digest
from compare_refinements import checked_state,physical
from elasticbem.benchmark_history import plastic_work_increment
from verify_curved_sources import CurvedSector


def main():
    names=['nonlinear_a16_r20_band16_fixed_boundary','nonlinear_a16_r24_band20','nonlinear_a16_r28_band24_fixed_boundary']
    models=[read(OUT/'C3'/n/'input.json') for n in names]
    boundaries=[]
    for model in models:
        region=model['regions'][0].copy();region.pop('plastic_support');boundaries.append(region)
    assert boundaries[0]==boundaries[1]==boundaries[2]
    assert len({m['normal_pressure'] for m in models})==1
    rows=[]
    for name,model in zip(names,models):
        folder=OUT/'C3'/name;report=read(folder/'report.json')
        interrupted=read(folder/'interrupted_for_verified_batch.json');prefix=read(folder/'interrupted_prefix_frames.json')
        assert hashlib.sha256((folder/'interrupted_prefix_frames.json').read_bytes()).hexdigest().upper()==interrupted['accepted_frames_sha256']
        raw=read(folder/'frames.json')['frames'];assert raw[:len(prefix['frames'])]==prefix['frames']
        states=[checked_state(f) for f in raw];old_checks=read(folder/'interrupted_prefix_physical.json');checks=read(folder/'physical.json')
        assert old_checks==checks[:len(old_checks)] and len(states)==len(checks)+1
        assert all(len(s.factors)==i for i,s in enumerate(states))
        assert all(a.signature==b.signature and b.factors[:-1]==a.factors for a,b in zip(states,states[1:]))
        strict=physical(checks)
        cells=[CurvedSector(*s['curved_sector']) for s in model['regions'][0]['plastic_support']]
        values=[plastic_work_increment(cells,a.plastic_states,b.plastic_states) for a,b in zip(states,states[1:])]
        np.testing.assert_allclose(values,report['work_increments'],rtol=1e-12,atol=1e-16)
        assert abs(sum(values)-report['cumulative_work'])<1e-14
        large=report.get('large_increment')
        if report['status']=='ACCEPTED_PATH':
            assert states[-1].factors==(.5,.75,.9,1.) and large and 'physical' in large
            large_state=checked_state(read(folder/'large_increment_accepted.json'));assert large_state.factors==(.5,1.)
            work=values[0]+plastic_work_increment(cells,states[1].plastic_states,large_state.plastic_states)
            np.testing.assert_allclose(work,large['cumulative_work'],rtol=1e-12,atol=1e-16)
            strict=physical(checks+[large['physical']])
        else:assert report['failure']['parent_preserved']
        rows.append(dict(name=name,status=report['status'],accepted=len(checks),cumulative_work=sum(values),
            failure_code=None if report.get('failure') is None else report['failure']['code'],
            failed_physical_checks=None if report.get('failure') is None else report['failure']['detail'],
            strict_physical=strict,prefix_bitwise_preserved=True,independent_recount=read(folder/'independent_recount.json') if (folder/'independent_recount.json').exists() else None,
            area=read(folder/'area_gauss24/report.json') if (folder/'area_gauss24/report.json').exists() else None,input_hash=digest(folder/'input.json')))
    write(OUT/'C3/fixed_boundary_radial_study.json',dict(status='UNDETERMINED',fixed_boundary_and_material_verified=True,
        history_work_regression='PASS',rows=rows,scope='Three radial levels. Angular/geometry studies and unresolved independent diagnostics remain separate. No P8 release.'))


if __name__=='__main__':main()
