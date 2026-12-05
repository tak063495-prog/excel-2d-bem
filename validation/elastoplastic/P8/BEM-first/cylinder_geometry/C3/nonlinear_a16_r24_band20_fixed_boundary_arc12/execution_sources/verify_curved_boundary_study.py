"""Separate radial-source and geometry-preserving boundary studies."""
import copy
import numpy as np
from cylinder_geometry_audit import OUT
from relocate_case3 import read,write,digest
from compare_refinements import checked_state,physical
from elasticbem.meshes import Mesh
from elasticbem.benchmark_history import plastic_work_increment
from verify_curved_sources import CurvedSector


def verify(folder):
    model=read(folder/'input.json');report=read(folder/'report.json');steps=read(folder/'physical.json')
    states=[checked_state(s) for s in read(folder/'frames.json')['frames']]
    assert len(states)==len(steps)+1==report['accepted']+1
    assert all(len(s.factors)==i and all(p.step==i for p in s.plastic_states) for i,s in enumerate(states))
    assert all(b.signature==a.signature and b.factors[:-1]==a.factors for a,b in zip(states,states[1:]))
    cells=[CurvedSector(*s['curved_sector']) for s in model['regions'][0]['plastic_support']]
    work=[plastic_work_increment(cells,a.plastic_states,b.plastic_states) for a,b in zip(states,states[1:])]
    np.testing.assert_allclose(work,report['work_increments'],rtol=2e-12,atol=1e-16)
    np.testing.assert_allclose(sum(work),report['cumulative_work'],rtol=2e-12,atol=1e-16)
    if report['status']=='ACCEPTED_PATH':
        assert states[-1].factors==(.5,.75,.9,1.)
        large=checked_state(read(folder/'large_increment_accepted.json'))
        assert large.signature==states[-1].signature and large.factors==(.5,1.)
        lw=work[0]+plastic_work_increment(cells,states[1].plastic_states,large.plastic_states)
        np.testing.assert_allclose(lw,report['large_increment']['cumulative_work'],rtol=2e-12,atol=1e-16)
        steps=steps+[report['large_increment']['physical']]
    else:
        assert report['status']=='UNDETERMINED' and report['failure']['parent_preserved']
        assert report['failure']['factor']==(.5,.75,.9,1.)[len(steps)]
    checks=physical(steps)
    mesh=Mesh(model['regions'][0]['vertices'],model['regions'][0]['elements'],2,2)
    return dict(name=folder.name,status=report['status'],accepted=len(states)-1,n_boundary=mesh.x.size,
        source_cells=len(cells),strict_physical=checks,cumulative_work=sum(work),
        failed_candidate=None if report['failure'] is None else report['failure'],input_hash=digest(folder/'input.json'))


def main():
    base=OUT/'C3';original=read(base/'nonlinear_a16_r24_band20/input.json')
    source=original['regions'][0]['plastic_support'];rows=[]
    for tag in ('','_fixed_boundary_arc2','_fixed_boundary_arc4','_fixed_boundary_arc8','_fixed_boundary_arc16'):
        name='nonlinear_a16_r24_band20'+tag;folder=base/name
        if not (folder/'report.json').exists():continue
        model=read(folder/'input.json');assert model['regions'][0]['plastic_support']==source
        assert model['regions'][0]['material']==original['regions'][0]['material']
        rows.append(verify(folder))
    union=[]
    for rings,band in ((20,16),(24,20),(28,24)):
        folder=base/f'nonlinear_a16_r{rings}_band{band}_fixed_boundary_union3'
        union.append(verify(folder))
    radial=[];boundary=None
    for rings,band in ((20,16),(24,20),(28,24)):
        folder=base/f'nonlinear_a16_r{rings}_band{band}_fixed_boundary_arc4'
        if not (folder/'report.json').exists():continue
        model=read(folder/'input.json');region=copy.deepcopy(model['regions'][0]);region.pop('plastic_support')
        if boundary is None:boundary=region
        else:assert region==boundary,'A radial comparison changed the boundary or material.'
        radial.append(verify(folder))
    write(base/'boundary_source_study.json',dict(status='REGRESSION_PASS',boundary_study=rows,radial_study=radial,axis_only_study=union,
        P8_status='UNDETERMINED',scope='Verified histories and controlled factors only. Missing stages are not accepted, no release authorization.'))
    print('controlled boundary/source history regression PASS',len(rows),len(radial),flush=True)


if __name__=='__main__':main()
