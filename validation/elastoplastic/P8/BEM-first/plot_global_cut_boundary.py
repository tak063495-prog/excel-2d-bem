"""Scientific plot of saved directional and active-face observations."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from relocate_case3 import HERE,read,write,digest


def main():
    folder=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5/global_cut_boundary';report=read(folder/'report.json')
    rows=[r for r in report['rows'] if r['cut'].isdigit()];positive=sorted([r for r in rows if r['sign']==1.],key=lambda r:r['h'])
    negative=sorted([r for r in rows if r['sign']==-1.],key=lambda r:r['h'])
    first=next(r for r in rows if r['sign']==1. and r['armijo_decrease']);last=next(r for r in rows if r['sign']==1. and r['cut']=='23')
    fig,axes=plt.subplots(1,2,figsize=(11,4.4),layout='constrained');a,b=axes
    for values,color,label in ((positive,'#245b8a','FD from positive ray'),(negative,'#c56d21','FD from negative ray')):
        a.plot([r['h'] for r in values],[r['merit_slope'] for r in values],'.-',color=color,label=label)
        b.step([r['h'] for r in values],[len(r['cell15_faces']) for r in values],where='mid',color=color,label=label)
    a.axhline(-1,color='black',ls='--',lw=1,label='Current analytic prediction');a.axhline(0,color='gray',lw=.8)
    a.scatter([last['h']],[last['merit_slope']],color='#b02a2a',s=50,zorder=5,label='Last original candidate (rejected)')
    a.scatter([first['h']],[first['merit_slope']],color='#208446',s=50,zorder=5,label='First extra candidate (decreases norm)')
    for axis in axes:
        axis.set_xscale('log');axis.axvspan(2.**-23,1.,color='gray',alpha=.1)
        axis.axvline(2.**-23,color='gray',ls=':',lw=1);axis.grid(alpha=.25);axis.set_xlabel('Step factor alpha (log scale)')
    a.set_yscale('symlog',linthresh=1.);a.set_ylim(-12.,25.);a.set_ylabel('r dot finite-step derivative / (r dot r)');a.set_title('Residual direction at the failed Newton point')
    a.legend(fontsize=7,loc='upper right');b.set_yticks([0,1,2]);b.set_ylim(-.15,2.15);b.set_ylabel('Number of returned active faces');b.set_title('Mohr-Coulomb support 15');b.legend(fontsize=8)
    fig.suptitle(f'Case3, F={report["F"]:.9f}; shaded region: original 24 candidates\nAlgebraic residual probes, not an equilibrium loading path',fontsize=11)
    fig.savefig(folder/'cut_boundary.png',dpi=180);plt.close(fig)
    write(folder/'figure_provenance.json',dict(data_hash=digest(folder/'report.json'),driver_hash=digest(HERE/'plot_global_cut_boundary.py'),
        native_minimum_step=2.**-23,first_extra_decreasing_cut=int(first['cut']),source='Saved actual residual and active-face probes.'))
    assert np.isfinite([r['merit_slope'] for r in rows]).all()


if __name__=='__main__':main()
