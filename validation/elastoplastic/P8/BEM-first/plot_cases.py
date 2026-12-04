"""Actual accepted BEM fields only; no inferred displacement at failed F."""
import argparse,copy,hashlib,json,sys,traceback
from pathlib import Path
REPO=Path(__file__).resolve().parents[4];sys.path.insert(0,str(REPO/'source/elastic_bem_unified'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from threadpoolctl import threadpool_limits
from elasticbem.meshes import Mesh
from elasticbem.material import Material
from elasticbem.constitutive_mc import MCParameters,PlasticState
from elasticbem.plastic_support import SupportCell,PolynomialStress
from elasticbem.elastoplastic import CoupledState
from elasticbem.adaptive_support import AdaptiveSolver
from elasticbem.precision import QuadraturePolicy


def decode(mesh,spec,frame):
    mask=np.zeros(mesh.x.shape,bool);known=np.zeros_like(mesh.x)
    for bc in spec['boundary_conditions']:
        for e in bc['elements']:
            rows=slice(mesh.nfield*e,mesh.nfield*(e+1));mask[rows]=np.array(bc['type'])=='u';known[rows]=np.asarray(bc['values'])
    z=np.array(frame['coupled']['boundary_unknown']).reshape(-1,2)*mesh.scale;load=frame['coupled']['factors'][-1] if frame['coupled']['factors'] else 0.
    return np.where(mask,load*known,z),np.where(mask,z*spec['material']['E']/mesh.scale,load*known)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--latest',action='store_true');args=parser.parse_args()
    root=REPO/'validation/elastoplastic/P8/BEM-first';out=root/('figures_latest' if args.latest else 'figures');out.mkdir(parents=True,exist_ok=True);datasets=[]
    for case in ([1,2,3,4] if args.latest else [1,2,4]):
        folders=[('typed_branch',root.parent/'Case3_typed_continuation')] if case==3 else [('aligned_h05',root/f'B1/Case{case}_aligned_h05')] if args.latest else [('baseline',root/f'B0/Case{case}_v2'),('aligned_h1',root/f'B1/Case{case}_aligned_h1')]
        for label,folder in folders:
            if not (folder/'report.json').exists():continue
            model=json.loads((folder/'input.json').read_text(encoding='utf-8'));accepted=json.loads((folder/'accepted.json').read_text(encoding='utf-8'));report=json.loads((folder/'report.json').read_text(encoding='utf-8'));frame=accepted['frames'][-1];spec=model['regions'][0]
            if len(model['regions'])!=1 or any(s.get('degree',0)!=0 for s in spec['plastic_support']):raise ValueError('This first renderer decodes single-region fixed P0 cases only.')
            identity=copy.deepcopy(model);identity.pop('load_steps',None);identity.pop('nonlinear',None)
            assert hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()==frame['coupled']['signature'],'Plot input/state signature mismatch.'
            if model.get('gravity_direction',[0.,-1.])!=[0.,-1.]:raise ValueError('This renderer requires the fixed vertical gravity direction.')
            states=tuple(PlasticState.from_dict(s) for s in frame['coupled']['plastic_states']);state=CoupledState(frame['coupled']['signature'],frame['coupled']['boundary_unknown'],states,frame['coupled']['factors']);assert state.fingerprint()==frame['coupled']['fingerprint']
            ep=np.array([s.plastic_strain for s in states]);datasets.append(dict(case=case,label=label,folder=folder,model=model,accepted=accepted,report=report,spec=spec,frame=frame,ep=ep,states=states))
    signed=max([float(np.max(abs(d['ep']))) for d in datasets]+[1e-12]);shearmax=max([float(np.max(np.ptp(np.linalg.eigvalsh(d['ep']),axis=1))) for d in datasets]+[1e-12]);rows=[]
    with threadpool_limits(1):
        for data in datasets:
            case,label=data['case'],data['label'];spec=data['spec'];model=data['model'];frame=data['frame'];mesh=Mesh(spec['vertices'],spec['elements'],2,2,model.get('integration'));u,t=decode(mesh,spec,frame);cells=[SupportCell(s['vertices']) for s in spec['plastic_support']];points=np.array([c.center for c in cells]);m=spec['material'];parameters=MCParameters(m['E'],m['nu'],m['c'],m['phi_deg'],m.get('psi_deg',0.));sources=[]
            for cell,state in zip(cells,data['states']):
                P=parameters.elastic.stress(state.plastic_strain)
                if np.any(P):sources.append((cell,PolynomialStress(cell.center,{(0,0):P})))
            mesh.plastic_sources=tuple(sources);material=Material(E=m['E'],nu=m['nu'],gamma=m['gamma']*frame['coupled']['factors'][-1],dimension=2,state=model.get('state','plane_strain'),log_reference=m.get('log_reference',1.))
            evaluator=object.__new__(AdaptiveSolver);evaluator.policy=QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=2000000);uv,sv,reports=evaluator._constant_fields2d(points,dict(mesh=mesh,mat=material),u,t)
            if not all(r['converged'] for r in reports):raise RuntimeError('Plot sample field quadrature unmet; no substituted field.')
            ep=data['ep'];gamma=np.ptp(np.linalg.eigvalsh(ep),axis=1);fig,axes=plt.subplots(2,3,figsize=(14,8),constrained_layout=True);ax=axes[0,0];s=np.linspace(-1,1,11)[:,None]
            for e in range(mesh.ne):
                x=mesh.geometry(e,s)[0];du=mesh.shape(s)@u[mesh.nfield*e:mesh.nfield*(e+1)];ax.plot(x[:,0],x[:,1],color='.7',lw=.5);ax.plot(x[:,0]+10*du[:,0],x[:,1]+10*du[:,1],color='navy',lw=.7)
            ax.quiver(points[:,0],points[:,1],10*uv[:,0],10*uv[:,1],angles='xy',scale_units='xy',scale=1,width=.003)
            ax.set_title('BEM boundary and sampled displacement x10')
            for ax,values,title,positive in zip([axes[0,1],axes[0,2],axes[1,0],axes[1,1]],[ep[:,0,0],ep[:,1,1],ep[:,0,1],gamma],['plastic strain xx','plastic strain yy','plastic strain xy (tensor)','max engineering plastic shear (3D)'],[False,False,False,True]):
                collection=PolyCollection([c.vertices for c in cells],array=values,cmap='magma' if positive else 'coolwarm',edgecolors='.35',linewidths=.35);collection.set_clim(0 if positive else -signed,shearmax if positive else signed);ax.add_collection(collection);ax.autoscale_view();ax.set_title(title);fig.colorbar(collection,ax=ax,label='strain (dimensionless)')
            curve=[];point=np.array([4.61182336182336,10.]);e,st,distance=min(((e,*mesh.closest(e,point)) for e in range(mesh.ne)),key=lambda a:a[2]);assert distance<1e-9
            for f in data['accepted']['frames']:
                if f['coupled']['factors'] and f['coupled']['factors'][-1]==1.:
                    fu,_=decode(mesh,spec,f);value=float(mesh.shape(st[None])[0]@fu[mesh.nfield*e:mesh.nfield*(e+1),1]);curve.append([value,f['strength_factor']])
            curve=np.array(curve);requested=data['report'].get('requested_strength');title=f'Accepted roots; next F={requested:.3g} unresolved' if requested is not None else 'Accepted branch end; Fs not established'
            axes[1,2].plot(-curve[:,0],curve[:,1],'.-');axes[1,2].set(xlabel='downward control displacement (m)',ylabel='equilibrium F (not Fs)',title=title);axes[1,2].grid(alpha=.2)
            for ax in axes.ravel()[:5]:ax.set_aspect('equal');ax.set(xlabel='x (m)',ylabel='y (m)')
            fig.suptitle(f'Case{case} / {label} / accepted F={frame["strength_factor"]:.4g}; fixed P0, off-node spatial gate not certified')
            prefix=out/f'Case{case}_{label}';fig.savefig(prefix.with_suffix('.png'),dpi=145);plt.close(fig)
            np.savez_compressed(prefix.with_suffix('.npz'),points=points,displacement=uv,stress=sv,plastic_strain=ep,max_engineering_plastic_shear=gamma,boundary_displacement=u,boundary_traction=t,F_displacement_curve=curve)
            rows.append(dict(case=case,variant=label,F=frame['strength_factor'],failed_requested_F=requested,failure_code=data['report'].get('error_code'),maximum_sampled_displacement_m=float(max(np.max(np.linalg.norm(uv,axis=1)),np.max(np.linalg.norm(u,axis=1)))),max_plastic_engineering_shear=float(max(gamma)),deformation_display_scale=10,degree=0,independent_off_node_constitutive_audit='Separate path audit required; these are state-point maps',input_state_signature_verified=True,input_hashes={n:hashlib.sha256((data['folder']/n).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for n in ['input.json','accepted.json','report.json']}))
            print(json.dumps(rows[-1]),flush=True)
    (out/'report.json').write_text(json.dumps(dict(status='ACTUAL_BEM_DATA_ONLY',cases=rows,driver_LF_sha256=hashlib.sha256(Path(__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest(),scope='P0 support values and independently evaluated displacement samples; common strain color ranges; no inferred failed-root displacement or Fs'),indent=2),encoding='utf-8',newline='\n')


if __name__=='__main__':main()
