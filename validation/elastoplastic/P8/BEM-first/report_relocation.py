"""Compare identical frozen world samples, path work and equilibrium residuals."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from compare_refinements import physical,verify_srm,yield_witness
from relocate_case3 import HERE,ROOT,SupportCell,digest,read,write


def stats(values,weights):
    return dict(maximum=float(values.max()),rms=float(np.sqrt(np.mean(values**2))),p50=float(np.median(values)),
                p95=float(np.quantile(values,.95)),p99=float(np.quantile(values,.99)),
                weighted_rms=float(np.sqrt(np.average(values**2,weights=weights))),samples=len(values))


def main(root):
    frozen=read(root/'frozen.json');base=ROOT/frozen['base'];h=read(root/'holdout.json');points=np.array(h['points'])
    design=np.array(read(root/'design.json')['points']).reshape(-1,2)
    distance=float(cKDTree(design).query(points)[0].min())
    assert distance>1e-9 and digest(root/'holdout.json')==frozen['independent_hash']
    before=read(base/'input.json');old_cells=[SupportCell(s['vertices']) for s in before['regions'][0]['plastic_support']]
    area=np.repeat([s.measure/8 for s in old_cells],8)
    if len(area)!=h['existing_independent']:raise ValueError('Invalid area strata.')
    dense=slice(50,50+len(area));radius=np.linalg.norm(points[dense]-[16.,4.],axis=1)
    output={};timings=[]
    for label in ('R0','R1','R2','R3'):
        folder=base if label=='R0' else root/label
        model=read(folder/'input.json');support=model['regions'][0]['plastic_support']
        assert len(support)==len(old_cells) and all(s.get('degree',0)==0 for s in support)
        spec=model['regions'][0]
        assert all(spec[k]==before['regions'][0][k] for k in ('material','boundary_conditions','vertices','elements'))
        monitor=root/label/'holdout';run=read(folder/'run.json') if label!='R0' else None
        if run and run['accepted']==0:
            output[label]=run
            continue
        meta=read(monitor/'report.json')
        if meta['status']=='WITNESS_UNDETERMINED':
            output[label]=dict(run=run,status=meta['status'],cause=meta.get('error_code'))
            continue
        assert meta['points']==h['points'] and meta['parent_preserved']
        rows=read(monitor/'frames.json');states=verify_srm(folder)
        path=[(f['strength_factor'],f['gravity_load_factor']) for f in rows]
        assert path==[(s.strength_factor,s.coupled.factor) for s in states[1:]]
        baseline=read(root/'R0/holdout/frames.json')
        assert path==[(f['strength_factor'],f['gravity_load_factor']) for f in baseline[:len(rows)]]
        val=np.max([f['relative_errors'] for f in rows],axis=0)
        ref=np.max([f['relative_errors'] for f in baseline[:len(rows)]],axis=0)
        per_radius={}
        for low,high in zip([0,.06,.18,.45,1.35],[.06,.18,.45,1.35,np.inf]):
            mask=(radius>=low)&(radius<high)
            if mask.any():per_radius[f'{low:g}-{high:g}']=stats(val[dense][mask],area[mask])
        cells=[SupportCell(s['vertices']) for s in support]
        work=[]
        for parent,new in zip(states,states[1:]):
            work.append(float(sum(c.measure*np.sum(b.stress*(b.plastic_strain-a.plastic_strain))
                          for c,a,b in zip(cells,parent.coupled.plastic_states,new.coupled.plastic_states))))
        checks=read(folder/'physical.json')
        output[label]=dict(full_path=len(rows)==len(baseline),path=path,states=len(cells),supports=len(cells),coefficients=4*len(cells),
                           boundary_dof=len(states[-1].coupled.boundary_unknown),fixed50=float(val[:50].max()),matched_baseline_fixed50=float(ref[:50].max()),
                           established_independent=stats(val[dense],area),matched_baseline_independent=stats(ref[dense],area),
                           new_seed=stats(val[dense.stop:],np.ones(len(val)-dense.stop)),by_radius_on_established_points=per_radius,
                           yield_condition=yield_witness(rows,h['points'],spec['material']),increments=work,cumulative_work=sum(work),
                           physical=physical([f['physical_checks'] for f in checks]),run=run,Fs=None)
        if run:timings.append((label,run['seconds'],meta['seconds'],run['process_peak_bytes']))
    write(root/'report.json',dict(R0_R3=output,minimum_design_holdout_separation_m=distance,
          holdout_points=len(points),P8='UNMET',adoption='Experimental; finite samples only. Timing is one cold trial per layout.'))
    lines=['# Case3 の応力点再配置','',
           '境界2058自由度、144支持、144状態点、P0の576係数を固定した。設計には基準配置の576点を使い、全配置を同じ1423点で独立に評価した。','',
           '| 配置 | 受理段階 | 固定50点の最大 | 独立1152点の最大 | 同・面積重み付きRMS | 新規221点の最大 | 降伏超過の最大（正規化） |',
           '|---|---:|---:|---:|---:|---:|---:|']
    for label,row in output.items():
        if 'fixed50' in row:
            independent=row['established_independent']
            lines.append(f"| {label} | {len(row['path'])} | {row['fixed50']:.2%} | {independent['maximum']:.2%} | {independent['weighted_rms']:.2%} | {row['new_seed']['maximum']:.2%} | {row['yield_condition']['relative_excess']:.2%} |")
    lines+=['','R0は元の配置、R1は状態点のみ移動、R2は支持と状態点を移動、R3は設計点の構成誤差の勾配を使った異方性配置である。全試行で元の材料・境界・荷重経路を維持した。','',
            '1%の空間基準を超える配置は採用を保留する。安全率は未確定。独立誤差は受理した荷重段階ごとに再生し、面積重みは元の支持の面積で固定した。','',
            '![凹角周辺の支持と状態点、同じ点と色域で比較した独立誤差](corner_layouts.png)','',
            '[距離別統計・累積散逸・物理残差](report.json) · [各配置1回の計測](raw_timings.csv) · [設計点・独立点の固定条件](frozen.json)','']
    (root/'RESULTS.md').write_text('\n'.join(lines),encoding='utf-8',newline='\n')
    with (root/'raw_timings.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f);w.writerow(['layout','layout_setup_and_solve_s','independent_audit_s','solver_process_peak_bytes']);w.writerows(timings)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=HERE/'r_adaptivity');main(p.parse_args().root)
