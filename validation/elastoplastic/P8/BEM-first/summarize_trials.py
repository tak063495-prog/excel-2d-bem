"""Verify each reported refinement against accepted tensors and matched histories."""
import argparse
import json
from pathlib import Path
from compare_refinements import HERE,compare_case,cylinder_field_difference,read,recount_cylinder,verify_srm


def summarize(root):
    summary={'cylinders':{},'slopes':{},'matched_cylinder_fields':{},'tolerance':.01,'Fs':None}
    baseline=HERE/'B0/cylinder_incremental_dissipation'
    previous=baseline
    for name in ('cylinder32-corrected','cylinder32-r24','cylinder32-r27','cylinder32-band','cylinder40-band'):
        folder=root/name
        if not folder.exists():continue
        result=read(folder/'report.json')
        if result['status']!='COMPLETED_EQUILIBRIA_ONLY':
            summary['cylinders'][name]=dict(status=result['status'],reason=result['error_code'],accepted_steps=len(result['steps']))
            continue
        entry=recount_cylinder(folder)
        summary['cylinders'][name]=entry
        others=(baseline,previous,root/'cylinder32-r24') if name=='cylinder32-band' else (baseline,previous)
        for other in dict.fromkeys(others):
            summary['matched_cylinder_fields'][f'{other.name} -> {name}']=cylinder_field_difference(other,folder)
        previous=folder
    for label in ('fixed-L3-corrected','fixed-L4-corrected','corrected-L5','adaptive','linear','fan','fan-active','adaptive-extended','trained-linear','trained-split','trained-split-active'):
        for case in range(1,5):
            name=f'Case{case}-{label}'
            folder=root/name
            if not folder.exists():continue
            failure=read(folder/'failure.json') if (folder/'failure.json').exists() else None
            if (folder/'holdout/report.json').exists():
                entry=compare_case(root,case,label,allow_short=True)
            elif failure:
                parent=folder
                if label=='adaptive-extended' and not (folder/'accepted.json').exists():
                    parent=root/f'Case{case}-adaptive'
                    assert read(folder/'retry.json')['parent']==read(parent/'accepted.json')['fingerprint']
                frames=verify_srm(parent)
                assert failure['accepted_frames']==len(frames)-1
                entry=dict(full_reference_prefix=False,accepted_frames=len(frames)-1,verified_parent=parent.name,holdout_measured=False)
            else:raise ValueError(f'{name} does not yet have a final comparison or a rejection.')
            if failure:
                entry['rejection']={k:failure[k] for k in ('code','gravity','F','accepted_frames')}
            summary['slopes'][name]=entry
    return summary


def markdown(data):
    lines=['# 同一荷重経路での細分比較','',
           '## 円筒','',
           '四つの受理増分を面積と応力・塑性ひずみテンソルから再集計した。元の16角分割の累積散逸誤差は1.699%。',
           '誤差は理論解との相対差。大増分との差は負荷係数0.5から1への一回の増分で再計算した散逸との相対差。','',
           '| 試行 | 状態点 | 散逸 | 応力 | 変位 | 塑性域半径 | 大増分との差 |',
           '|---|---:|---:|---:|---:|---:|---:|']
    for key,c in data['cylinders'].items():
        if 'supports' not in c:
            lines.append(f"| [{key}]({key}/report.json) | — | {c['status']} | — | — | — | — |")
            continue
        lines.append(f"| [{key}]({key}/report.json) | {c['supports']} | {c['relative_error']:.3%} | {c['stress_error']:.3%} | {c['displacement_error']:.3%} | {c['front_error']:.3%} | {c['increment_sensitivity']:.2e} |")
    lines+=['','### 同じ25点での解の変化','','| 分割の比較 | 応力 | 変位 |','|---|---:|---:|']
    for key,row in data['matched_cylinder_fields'].items():lines.append(f"| {key} | {row['stress']:.3%} | {row['displacement']:.3%} |")
    lines+=['','## 斜面','',
            '基準と各試行を、実際に受理した共通の荷重経路で比較した。途中で停止した系列は受理済みの段階数を示す。Fsは全Caseで未確定。','',
            '| 試行 | 受理段階／基準段階 | 50点最大・元の解 | 50点最大・今回 | 元の3点・今回 | 停止理由 |',
            '|---|---:|---:|---:|---:|---|']
    for key,row in data['slopes'].items():
        reason=row.get('rejection',{}).get('code','')
        if 'all_after' not in row:
            lines.append(f"| [{key}]({key}/failure.json) | {row['accepted_frames']} | — | — | — | {reason} |")
            continue
        lines.append(f"| [{key}]({key}/holdout/report.json) | {len(row['load_prefix'])}/{row['reference_frames']} | {row['all_before']:.3%} | {row['all_after']:.3%} | {row['corner_after']:.3%} | {reason} |")
    lines+=['','[各段階の生データと物理残差の最大値](comparison.json)','']
    return '\n'.join(lines)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);p.add_argument('--markdown',type=Path);args=p.parse_args()
    data=summarize(HERE/'refinement')
    args.out.write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf-8',newline='\n')
    if args.markdown:args.markdown.write_text(markdown(data),encoding='utf-8',newline='\n')
