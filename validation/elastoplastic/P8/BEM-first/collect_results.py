"""Separate targeted software regression from unresolved P8 benchmark gates."""
import hashlib,json,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[3]


def read(path):return json.loads((ROOT/path).read_text(encoding='utf-8'))


def main():
    software=[]
    paths=['B2/regression/report.json','B2/nonuniform_fields/report.json','B2/srm_monitor/report.json','B2/mixed_degree/report.json','B2/p2_integral_regression/report.json','B2/p0_regression/spatial/report.json','B2/p0_regression/parallel/report.json','B2/p0_regression/benchmark_history/report.json','B2/cli_guards.json']
    paths += [p.relative_to(ROOT).as_posix() for p in sorted((ROOT/'B2/p0_regression/assembly').glob('*_result.json'))]
    assert len(paths)==15
    for path in paths:
        result=read(path);assert result['status']=='PASS',(path,result['status'])
        software.append(dict(path=path,status=result['status'],LF_sha256=hashlib.sha256((ROOT/path).read_bytes().replace(b'\r\n',b'\n')).hexdigest()))
    roots=[]
    for case in [1,2,4]:
        for label,path in [('baseline',f'B0/Case{case}_v2'),('aligned_h1',f'B1/Case{case}_aligned_h1'),('aligned_h05',f'B1/Case{case}_aligned_h05')]:
            result=read(path+'/report.json');model=read(path+'/input.json');state=read(path+'/accepted.json')
            assert result['parent_preserved'] and result['Fs'] is None
            roots.append(dict(case=case,variant=label,last_equilibrium_F=result['last_accepted_F'],unresolved_requested_F=result['requested_strength'],reason=result['error_code'],DOF=6*len(model['regions'][0]['elements']),state_points=len(state['frames'][-1]['coupled']['plastic_states']),accepted_frames=len(state['frames']),source=path,Fs=None))
    offnode=[read(f'B1/Case{case}_offnode_audit/report.json') for case in [1,2,4]]
    assert all(r['case']==case for case,r in zip([1,2,4],offnode))
    cylinder=[]
    boundary=None;supports=None
    for degree in [0,1,2]:
        path=f'B2/cylinder_same_boundary_p{degree}';r=read(path+'/report.json');model=read(path+'/input.json');region=model['regions'][0]
        geometry=dict(vertices=region['vertices'],elements=region['elements'],boundary_conditions=region['boundary_conditions'],material=region['material'],load_steps=model['load_steps'])
        partition=[s['vertices'] for s in region['plastic_support']]
        if boundary is None:boundary=geometry;supports=partition
        assert boundary==geometry and partition==supports
        cylinder.append(dict(degree=degree,status=r['status'],code=r.get('error_code'),force_imbalance=r['detail'].get('relative_force_imbalance'),seconds=r['seconds'],physical_supports=len(partition),material_points=len(partition)*[1,3,6][degree],source=path,performance_scope='One overlapping Windows run, not a matching-accuracy or repeated performance result; peak RSS not recorded.'))
    gates=json.loads((ROOT.parent/'gate_status.json').read_text(encoding='utf-8'));assert gates['status']=='UNMET' and not gates['main_merge_allowed'] and not gates['P9_advance_allowed']
    crosscheck=read('B1/corner_P2_crosscheck/report.json');assert crosscheck['status']=='PASS'
    result=dict(status='TARGETED_SOFTWARE_PASS_P8_UNMET',numeric_source_commit='fbb33b66bc946ef00cd4b4084ff4a93cd56e49a2',evidence_head_before_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),software_regressions=software,case_equilibria=roots,Case3_actual_stop=read('B1/Case3_actual_stop085/report.json'),Case3_history_correction=read('B1/Case3_history_correction.json'),offnode_audits=offnode,corner_witnesses=[read(f'B1/Case{case}_corner_witness/report.json') for case in [1,2,3,4]],corner_P2_crosscheck=crosscheck,cylinder_incremental_dissipation=read('B0/cylinder_incremental_dissipation/report.json')['mechanism'],same_boundary_cylinder=cylinder,main_merge_allowed=False,P9_advance_allowed=False,scope='Targeted Windows implementation regressions and actual BEM probes only; not full P8 release regression, Linux certification, stability, Fs, hp/FMM or matching-accuracy performance.')
    (ROOT/'results.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n');print(json.dumps(dict(status=result['status'],software_reports=len(software),case_runs=len(roots),offnode_statuses=[r['status'] for r in offnode])),flush=True)


if __name__=='__main__':main()
