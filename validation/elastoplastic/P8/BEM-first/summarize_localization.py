"""Summarize the initial L0/L1 trial without promoting diagnostics to P8 acceptance."""
import subprocess
from matplotlib import pyplot as plt
from localization_diagnostics import HERE,OUT,ROOT,read,write,digest

def main():
    summaries={}
    fig,(a,b)=plt.subplots(1,2,figsize=(11,4),layout='constrained')
    for path in sorted((OUT/'L1').glob('*/report.json')):
        d=read(path);cells=[c for f in d['frames'] for c in f['cells']]
        conditional=[c for c in cells if c['continuum']]
        rows=[]
        for f in d['frames']:
            valid=[c for c in f['cells'] if c['continuum']]
            rows.append(dict(step=f['step'],gravity=f['gravity'],conditional=len(valid),
                 minimum_symmetric_eigenvalue=min([c['continuum']['minimum_symmetric_eigenvalue']['value'] for c in valid],default=None)))
        summaries[path.parent.name]=dict(steps=len(d['frames']),plastic_records=sum(bool(c['active_faces']) for c in cells),
              conditional_records=len(conditional),undetermined=sum(c['rate_status'] in ('REPEATED_PRINCIPAL_STRESS','SINGULAR_CONSISTENCY') for c in cells),
              negative_rate_symmetric_records=sum(c['continuum']['minimum_symmetric_eigenvalue']['value']<-1e-9 for c in conditional),
              minimum_rate_symmetric=min([c['continuum']['minimum_symmetric_eigenvalue']['value'] for c in conditional],default=None),
              frame_summary=rows,report_hash=digest(path))
        a.plot([r['gravity'] for r in rows],[r['minimum_symmetric_eigenvalue'] for r in rows],marker='o',label=path.parent.name.replace('-corrected-L5',' L5').replace('cylinder32-band','Cylinder'))
    a.axhline(0,color='black',lw=.7);a.set(xlabel='Gravity factor / cylinder load factor',ylabel='Minimum eigenvalue of sym(Q/E)',title='Conditional continuum loading tangent')
    a.legend(fontsize=6)
    interface=read(OUT/'L0/interface_report.json')
    pairs=interface['frames'][-1]['pairs']
    for k in range(6):
        row=pairs[3*k:3*k+3]
        b.loglog([r['distance'] for r in row],[r['normalized_jump'] for r in row],marker='o',label=f'Interface {k+1}')
    b.set(xlabel='Distance from interface (m)',ylabel='Normalized total traction difference',title='Case 3 · final accepted gravity load')
    b.legend(fontsize=7);fig.savefig(OUT/'diagnostics.png',dpi=160);plt.close(fig)
    write(OUT/'report.json',dict(status='INITIAL_L0_L1_TRIAL_COMPLETE',cases=summaries,
          L0_maximum_independent_consistency_error=interface['maximum_independent_consistency_error'],
          L2='NOT_RUN',L3='NOT_RUN',L4='NOT_RUN',L5='DEFERRED_SEPARATE_MODEL',P8='UNMET',Fs=None))
    lines=['# PR15 初回試行','',
           '最新P8の278d665にPR15の計画を重ね、L0・L1を先行実装して保存済み受理履歴を診断した。材料と荷重経路は元の入力を用いた。','',
           '| 対象 | 受理増分 | 塑性点×増分 | 連続体接線を計算 | 重根等で未判定 | 最小固有値 sym(Q/E) |',
           '|---|---:|---:|---:|---:|---:|']
    for name,r in summaries.items():
        minimum='—' if r['minimum_rate_symmetric'] is None else f"{r['minimum_rate_symmetric']:.6g}"
        lines.append(f"| {name} | {r['steps']} | {r['plastic_records']} | {r['conditional_records']} | {r['undetermined']} | {minimum} |")
    lines+=['',
       '接線は3Dの物理せん断表記で構築し、音響テンソルは平面ひずみの面内法線で評価した。0〜πの180方向を走査し、各指標の局所極小を精密化した。連続体接線とBackward Eulerアルゴリズム接線を別々に保存した。','',
       '表の連続体指標は受理増分の活性面を固定した条件付き診断である。各法線・偏極方向の負荷可容性の網羅確認は残る。重根・特異行列では未判定とする。負の指標だけでCase3の非収束原因やFsを確定できない。','',
       'L0では凹角に最も近い共有辺6本の両側を3距離で評価し、5荷重段階をvirginから独立再生した。最終段階の最小距離での最大正規化traction差は0.00721%。距離を10分の1にすると差もほぼ10分の1になった。同じ36点の構成整合誤差は最大24.79%。','',
       '![条件付き音響指標と人工界面の応力](diagnostics.png)','',
       '弾性音響テンソルの解析値、関連・非関連単一面の微小増分、回転不変性、重根保護、既存の源積分・細分・混在次数回帰を確認した。全体BEMの再平衡、失敗直前の試行、L2の関連・硬化対照、L3の乗数求解、L4の過剰選点は未実施。この初回試行ではP8未達を維持する。','',
       '[再集計結果](report.json) · [静的レビュー](static_review.json) · [入力とソース](provenance.json)','',
       '再現する場合はリポジトリのルートで既存Python環境を使い、localization_diagnostics.py --folder 対象ディレクトリを実行する。界面はlocalization_interfaces.py --prepareで点を固定し、probe_case_corners.py --case 3 --input validation/elastoplastic/P8/BEM-first/refinement/Case3-corrected-L5 --out 新しい出力先 --frozen-points validation/elastoplastic/P8/BEM-first/localization_multiplier/L0/interface_points.jsonで独立再生する。保存済みinterface_fieldsに対してlocalization_interfaces.py、最後にsummarize_localization.pyで再集計する。','',
       'Staberらの本文の式22・31・37と仮定H2・H3を確認した。非関連MCの非対称接線と多面の方向可容性には追加の導出・検証が必要。[本文](https://matperso.minesparis.psl.eu/Donnees/data15/1537-staber21.pdf)',
       '非関連流れのメッシュ依存性についてはSabet・de Borstの本文を参照した。本試行からCase3の原因を特定するには追加の対照実験が必要。[本文](https://eprints.whiterose.ac.uk/id/eprint/148931/1/ShearLayer.pdf)','']
    (OUT/'RESULTS.md').write_text('\n'.join(lines),encoding='utf-8',newline='\n')
    sources=list((ROOT/'source/elastic_bem_unified/elasticbem').glob('*.py'))
    inputs=[HERE/'refinement'/name/f for name in summaries for f in ('input.json','accepted.json')]+[HERE/'refinement/cylinder32-band/frames.json']
    write(OUT/'provenance.json',dict(head=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip(),
          LF_sha256={p.relative_to(ROOT).as_posix():digest(p) for p in sources+inputs+[HERE/'localization_diagnostics.py',HERE/'localization_interfaces.py',HERE/'summarize_localization.py']},
          literature=['https://doi.org/10.1016/j.ijsolstr.2021.02.021','https://doi.org/10.1002/nag.2973']))
if __name__=='__main__':main()

