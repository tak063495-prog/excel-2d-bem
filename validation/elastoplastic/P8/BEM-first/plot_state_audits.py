"""Actual last-increment MC branches and finite path-monitor indicators."""
import hashlib,json,sys
from pathlib import Path
REPO=Path(__file__).resolve().parents[4];sys.path.insert(0,str(REPO/'source/elastic_bem_unified'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import ListedColormap,BoundaryNorm,LogNorm
from threadpoolctl import threadpool_limits
from elasticbem.constitutive_mc import MCParameters,PlasticState,integrate
from elasticbem.elastoplastic import CoupledState


def main():
    root=REPO/'validation/elastoplastic/P8/BEM-first';out=root/'figures_states';out.mkdir(exist_ok=True);rows=[];datasets=[]
    for case in [1,2,3,4]:
        folder=root.parent/'Case3_typed_continuation' if case==3 else root/f'B1/Case{case}_aligned_h05'
        model=json.loads((folder/'input.json').read_text(encoding='utf-8'));data=json.loads((folder/'accepted.json').read_text(encoding='utf-8'));spec=model['regions'][0];frame=data['frames'][-1];old=data['frames'][-2];F=frame['strength_factor'];m=spec['material']
        parameters=MCParameters(m['E'],m['nu'],m['c']/F,float(np.rad2deg(np.arctan(np.tan(np.deg2rad(m['phi_deg']))/F))),m.get('psi_deg',0.))
        states=[PlasticState.from_dict(s) for s in frame['coupled']['plastic_states']];parents=[PlasticState.from_dict(s) for s in old['coupled']['plastic_states']]
        assert len(model['regions'])==1 and len(states)==len(parents)==len(spec['plastic_support'])
        assert all(s.get('degree',0)==0 for s in spec['plastic_support'])
        for saved,values in [(frame,states),(old,parents)]:
            c=saved['coupled'];assert CoupledState(c['signature'],c['boundary_unknown'],tuple(values),tuple(c['factors'])).fingerprint()==c['fingerprint']
        branches=[];margins=[];maximum=0.
        with threadpool_limits(1):
            for state,parent in zip(states,parents):
                trial=integrate(state.strain[:2,:2],parameters,parent,model['state']);maximum=max(maximum,float(np.linalg.norm(trial.state.stress-state.stress)/max(1.,np.linalg.norm(state.stress))));branches.append(trial.report['branch'])
                margins.append(float(max(parameters.yield_normals@np.linalg.eigvalsh(state.stress)[::-1]-parameters.intercept)))
        assert maximum<1e-8
        audit_path=root/f'B1/Case{case}_offnode_audit/spatial_audit.json';audit=json.loads(audit_path.read_text(encoding='utf-8')) if audit_path.exists() else None
        witness_path=root/f'B1/Case{case}_corner_witness/report.json';witness=json.loads(witness_path.read_text(encoding='utf-8')) if witness_path.exists() else None
        datasets.append(dict(case=case,spec=spec,F=F,branches=branches,margins=margins,audit=audit,witness=witness,maximum=maximum,folder=folder))
    positive=[v for d in datasets if d['audit'] is not None for v in d['audit']['cell_indicators'] if v>0]+[v for d in datasets if d['witness'] is not None for v in d['witness']['last_frame']['relative_errors'] if v>0];upper=max([.01]+positive);names=['elastic','face','edge_max','edge_min','apex'];cmap=ListedColormap(['#d9d9d9','#3182bd','#e6550d','#756bb1','#de2d26']);norm=BoundaryNorm(np.arange(-.5,5.5),5)
    for d in datasets:
        assert set(d['branches'])<=set(names)
        cells=[np.array(s['vertices']) for s in d['spec']['plastic_support']];fig,axes=plt.subplots(1,2,figsize=(12,4),constrained_layout=True)
        collection=PolyCollection(cells,array=np.array([names.index(v) for v in d['branches']]),cmap=cmap,norm=norm,edgecolors='.4',linewidths=.4);axes[0].add_collection(collection);axes[0].autoscale_view();axes[0].set_title(f'Last accepted MC return branch; F={d["F"]:.5g}');bar=fig.colorbar(collection,ax=axes[0],ticks=np.arange(5));bar.ax.set_yticklabels(names)
        audit=d['audit']
        if audit is None and d['witness'] is not None:
            w=d['witness'];last=w['last_frame'];points=np.array(w['points']);values=np.array(last['relative_errors']);axes[1].add_collection(PolyCollection(cells,facecolors='white',edgecolors='.6',linewidths=.5));collection=axes[1].scatter(points[:,0],points[:,1],c=np.maximum(values,1e-10),s=65,cmap='magma',norm=LogNorm(vmin=1e-10,vmax=upper),edgecolors='black');fig.colorbar(collection,ax=axes[1],label='Relative residual (floor 1e-10)')
            for number,(point,value) in enumerate(zip(points,values)):
                axes[1].annotate(f'{100*value:.2f}%' if value>=1e-4 else f'{100*value:.1e}%',point,xytext=[(-6,-14),(6,-14),(6,6)][number],ha='right' if number==0 else 'left',textcoords='offset points')
            axes[1].set(xlim=(15.7,16.3),ylim=(3.7,4.3),title=f'Three-point witness through gravity={last["gravity_load_factor"]:g}, F={last["strength_factor"]:g}\nSpatial gate UNMET; gate=1%; other points not certified')
        elif audit is None:axes[1].text(.5,.5,'Independent path audit: NOT RUN here',ha='center',va='center',transform=axes[1].transAxes)
        else:
            assert len(audit['cell_indicators'])==len(cells)
            collection=PolyCollection(cells,array=np.maximum(audit['cell_indicators'],1e-10),cmap='magma',norm=LogNorm(vmin=1e-10,vmax=upper),edgecolors='.4',linewidths=.4);axes[1].add_collection(collection);axes[1].autoscale_view();fig.colorbar(collection,ax=axes[1],label='Maximum relative path residual per support (display floor 1e-10)')
            last=audit['replayed_frames'][-1];axes[1].set_title(f'Finite path monitor through gravity={last["gravity_load_factor"]:g}, F={last["strength_factor"]:g}\n{audit["status"]}; gate=0.01')
        for ax in axes:ax.set_aspect('equal');ax.set(xlabel='x (m)',ylabel='y (m)')
        fig.suptitle(f'Case{d["case"]}: fixed degree 0 supports; no stability or Fs conclusion');fig.savefig(out/f'Case{d["case"]}.png',dpi=145);plt.close(fig)
        rows.append(dict(case=d['case'],F=d['F'],branches=d['branches'],yield_function_max_kPa=d['margins'],return_replay_relative_error=d['maximum'],degree=0,independent_audit_status=audit['status'] if audit else d['witness']['status'] if d['witness'] else 'NOT_RUN_HERE',audit_scope='Through the explicitly labelled frame and queries; does not certify the final plotted branch or unsampled domain',input_hashes={name:hashlib.sha256((d['folder']/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for name in ['input.json','accepted.json']}))
    (out/'report.json').write_text(json.dumps(dict(status='ACTUAL_BEM_STATE_DATA',cases=rows,driver_LF_sha256=hashlib.sha256(Path(__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest()),indent=2),encoding='utf-8',newline='\n')


if __name__=='__main__':main()
