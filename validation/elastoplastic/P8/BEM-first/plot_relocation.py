"""Render frozen Case 3 support layouts and independent path errors on common axes."""
from matplotlib import pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
import numpy as np
from relocate_case3 import HERE, ROOT, read, SupportCell


def main():
    root=HERE/'r_adaptivity'
    base=ROOT/read(root/'frozen.json')['base']
    held=np.array(read(root/'holdout.json')['points'])
    labels=['R0','R1','R2','R3']
    values=[np.max([f['relative_errors'] for f in read(root/k/'holdout/frames.json')],axis=0)*100 for k in labels]
    norm=Normalize(0,max(v.max() for v in values))
    fig,axes=plt.subplots(2,4,figsize=(14,6),layout='constrained',sharex=True,sharey=True)
    for j,label in enumerate(labels):
        folder=base if label=='R0' else root/label
        support=read(folder/'input.json')['regions'][0]['plastic_support']
        cells=[SupportCell(s['vertices']) for s in support]
        xy=np.array([s.get('virgin_collocation_point',c.center) for s,c in zip(support,cells)])
        for ax in axes[:,j]:
            ax.add_collection(LineCollection([np.vstack([c.vertices,c.vertices[0]]) for c in cells],lw=.4,color='0.62'))
            ax.set(aspect='equal',xlim=(15.52,16.38),ylim=(3.73,4.26))
        axes[0,j].scatter(*xy.T,s=6,color='#24618a')
        axes[0,j].set_title(label)
        dots=axes[1,j].scatter(*held.T,s=5,c=values[j],cmap='inferno',norm=norm)
        axes[1,j].set_xlabel('x (m)')
    axes[0,0].set_ylabel('Material points · y (m)')
    axes[1,0].set_ylabel('Independent samples · y (m)')
    fig.colorbar(dots,ax=axes[1,:],label='Maximum over five accepted steps (%)',shrink=.8)
    fig.savefig(root/'corner_layouts.png',dpi=160)
    plt.close(fig)


if __name__=='__main__':main()
