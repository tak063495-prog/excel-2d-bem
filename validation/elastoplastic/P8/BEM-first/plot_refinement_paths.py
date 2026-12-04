"""Plot actual held-out path maxima and the accumulated work on accepted frames."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from refine_corner import HERE
from elasticbem.benchmarks import cylinder_reference


def reference_work(pressure):
    radius=cylinder_reference([1.],pressure)['plastic_radius']
    def integrand(r):
        s=cylinder_reference([r],pressure)
        ep=s['radial_displacement'][0]/r-(s['hoop_stress'][0]-.3*(s['radial_stress'][0]+s['axial_stress'][0]))/30000.
        return np.pi*10.*r*ep
    return quad(integrand,1.,radius,epsabs=1e-13,epsrel=1e-11)[0]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case-labels',nargs='+',default=['corrected-L5','adaptive'])
    parser.add_argument('--cylinder',default='cylinder32-corrected')
    parser.add_argument('--extra-cylinders',nargs='*',default=[])
    args=parser.parse_args();root=HERE/'refinement'
    fig,axes=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for case,ax in zip(range(1,5),axes.flat):
        baseline=root/f'Case{case}-baseline-verified'
        for tag,path in [('Original',baseline)]+[(name,root/f'Case{case}-{name}/holdout') for name in args.case_labels]:
            if not (path/'report.json').is_file():continue
            result=json.loads((path/'report.json').read_text())
            if result['status'] not in ('SPATIAL_GATE_UNMET_WITNESS','NO_VIOLATION_AT_SELECTED_POINTS'):continue
            frames=json.loads((path/'frames.json').read_text());x=np.arange(1,len(frames)+1)
            ax.plot(x,[100*max(f['relative_errors']) for f in frames],marker='o',label=tag)
        reference_frames=json.loads((baseline/'frames.json').read_text())
        ax.set_xticks(range(1,len(reference_frames)+1),[f"g={f['gravity_load_factor']:g}\nF={f['strength_factor']:g}" for f in reference_frames],fontsize=8)
        ax.axhline(1,color='black',ls=':',lw=1,label='1% criterion');ax.set_title(f'Case {case}');ax.set_ylabel('50-point maximum (%)');ax.grid(axis='y',alpha=.25)
        ax.legend(fontsize=8)
    fig.savefig(root/'slope_monitor_paths.png',dpi=160);plt.close(fig)
    fig,(ax,err)=plt.subplots(1,2,figsize=(10,4),layout='constrained')
    paths=[('16 sectors, 768 points',HERE/'B0/cylinder_incremental_dissipation')]
    for folder in [root/args.cylinder]+[root/tag for tag in args.extra_cylinders]:
        mesh=json.loads((folder/'refinement.json').read_text())
        tag='inner band' if mesh.get('inner_band_rings') else 'graded'
        paths.append((f"{mesh['angular']} sectors, {mesh['radial']} layers ({tag})",folder))
    for j,(name,folder) in enumerate(paths):
        steps=json.loads((folder/'work_history.json').read_text())['steps']
        assert [s['load_factor'] for s in steps]==[.5,.75,.9,1.]
        ax.plot([0.]+[10*s['load_factor'] for s in steps],[0.]+[s['cumulative']*1000 for s in steps],marker='o',label=name)
        row=json.loads((folder/'report.json').read_text())
        err.bar(j-.18,100*row['mechanism']['work_relative_error'],width=.36,color='tab:blue',label='Dissipation' if j==0 else None)
        err.bar(j+.18,100*row['detail']['stress_relative_error'],width=.36,color='tab:orange',label='Stress' if j==0 else None)
    err.set_xticks(range(len(paths)),[name.replace(', ','\n').replace(' (','\n(') for name,_ in paths],fontsize=8)
    err.axhline(1,color='black',ls=':',lw=1)
    err.set_ylabel('Error against axisymmetric reference (%)');err.legend()
    pressure=np.linspace(0.,10.,101)
    ax.plot(pressure,[1000*reference_work(p) for p in pressure],ls='--',color='black',label='Axisymmetric reference')
    ax.set(xlabel='Internal pressure (kPa)',ylabel='Cumulative dissipation (J per m of axial length)')
    ax.grid(alpha=.25);ax.legend();fig.savefig(root/'cylinder_work_path.png',dpi=160);plt.close(fig)


if __name__=='__main__':main()
