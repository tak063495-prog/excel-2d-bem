"""Independent full-path corner witnesses: a violation can disprove spatial PASS.

No selected-point success is promoted to a global spatial certificate. The
fixed geometry-based queries are distinct from all training material points.
"""
import argparse,copy,hashlib,json,sys,time,traceback
from pathlib import Path
REPO=Path(__file__).resolve().parents[4];sys.path.insert(0,str(REPO/'source/elastic_bem_unified'))
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.meshes import Mesh
from elasticbem.material import Material
from elasticbem.constitutive_mc import MCParameters,PlasticState,integrate
from elasticbem.elastoplastic import CoupledState,_elastic_strain
from elasticbem.plastic_support import SupportCell
from elasticbem.adaptive_support import AdaptiveConfig,AdaptiveSolver,_sample_cell
from elasticbem.precision import QuadraturePolicy,fields
from elasticbem.polynomial_state import PolynomialPatch
from elasticbem.strength_reduction import SRMFrame,SRMState
from plot_cases import decode


def compact_fields(evaluator,query,mesh,mat,u,t):
    displacement=[];stress=[];errors=[]
    for start in range(0,len(query),32):
        block=query[start:start+32]
        if any(P.degree for _,P in mesh.plastic_sources):
            uv,sv,reports=fields(block,mesh,mat,u,t,evaluator.policy)
        else:
            uv,sv,reports=evaluator._constant_fields2d(block,dict(mesh=mesh,mat=mat),u,t)
        if not all(r['converged'] for r in reports):raise RuntimeError('Field quadrature was not certified.')
        displacement.extend(uv);stress.extend(sv);errors.extend(r['error_estimate'] for r in reports)
    return np.array(displacement),np.array(stress),errors


def main():
    driver_hash=hashlib.sha256(Path(__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest()
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case',type=int,choices=range(1,5))
    parser.add_argument('--input',type=Path)
    parser.add_argument('--out',type=Path)
    parser.add_argument('--holdout',action='store_true',help='Also sample fixed rings and domain-wide off-node points, replaying the complete supplied path.')
    parser.add_argument('--frozen-points',type=Path,help='Replay the full path at a previously frozen set of independent world coordinates.')
    parser.add_argument('--reference-prefix',action='store_true',help='Compare only through the last published corner-witness frame.')
    parser.add_argument('--support-samples',choices=['training','complete'],help='Sample each support with the standard P6 tensor rule, optionally including its independent Halton audit.')
    args=parser.parse_args()
    if args.frozen_points:
        if args.holdout or args.support_samples or not args.out:parser.error('Frozen coordinates require their own output directory and sample set.')
        args.holdout=True
    if (args.input or args.out) and not (args.input and args.out and args.case):parser.error('Provide case, input and out together.')
    root=REPO/'validation/elastoplastic/P8/BEM-first';queries=np.array([[15.93,3.91],[16.07,3.91],[15.93,4.03]])
    if args.reference_prefix and args.out is None:parser.error('Prefix comparisons require a separate output directory.')
    if args.support_samples and (args.out is None or args.holdout):parser.error('Use a separate output directory for the support sample set.')
    if args.holdout:
        if args.out is None:parser.error('Holdout requires a separate output directory.')
        from scipy.stats import qmc
        angles=np.deg2rad([-165.,-120.,-68.,-14.,152.])
        directions=np.stack([np.cos(angles),np.sin(angles)],axis=1)
        rings=np.concatenate([[16.,4.]+r*directions for r in [.06,.18,.45,1.35]])
        shift=[np.sqrt(2.)-1.,np.sqrt(3.)-1.]
        lattice=((qmc.Halton(2,scramble=False).random(36)+shift)%1.)*[20.,10.]
        domain=lattice[lattice[:,1]<np.clip(20.-lattice[:,0],4.,10.)]
        queries=np.vstack([queries,rings,domain])
    if args.frozen_points:
        queries=np.asarray(json.loads(args.frozen_points.read_text(encoding='utf-8'))['points'],float)
        if queries.ndim!=2 or queries.shape[1]!=2 or not len(queries) or not np.isfinite(queries).all():raise ValueError('Invalid frozen independent coordinates.')
    failed=False
    for case in ([args.case] if args.case else [1,2,3,4]):
        folder=args.input or (root.parent/'Case3_typed_continuation' if case==3 else root/f'B1/Case{case}_aligned_h05')
        out=args.out or root/f'B1/Case{case}_corner_witness';out.mkdir(parents=True,exist_ok=True);start=time.perf_counter();frames=[]
        def write(name,data):(out/name).write_text(json.dumps(data,indent=2),encoding='utf-8',newline='\n')
        input_hashes={}
        try:
            inputs={}
            for name in ('input.json','accepted.json'):
                raw=(folder/name).read_bytes()
                input_hashes[name]=hashlib.sha256(raw.replace(b'\r\n',b'\n')).hexdigest()
                inputs[name]=json.loads(raw)
            model,data=inputs['input.json'],inputs['accepted.json'];spec=model['regions'][0];m=spec['material']
            supplied_frames=len(data['frames'])-1
            if args.reference_prefix:
                reference=json.loads((root/f'B1/Case{case}_corner_witness/frames.json').read_text(encoding='utf-8'))
                actual=[(f['strength_factor'],f['coupled']['factors'][-1]) for f in data['frames'][1:len(reference)+1]]
                if actual!=[(r['strength_factor'],r['gravity_load_factor']) for r in reference]:raise ValueError('Different load prefix.')
            assert len(model['regions'])==1 and model.get('gravity_direction',[0.,-1.])==[0.,-1.]
            identity=copy.deepcopy(model);identity.pop('load_steps',None);identity.pop('nonlinear',None);signature=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
            cells=[SupportCell(s['vertices']) for s in spec['plastic_support']]
            patches=[PolynomialPatch(c,s.get('degree',0)) for c,s in zip(cells,spec['plastic_support'])]
            offsets=np.r_[0,np.cumsum([len(p.points) for p in patches])]
            if any(p.degree for p in patches):
                identity=dict(model=signature,polynomial_state_scheme=1,points=np.concatenate([p.points for p in patches]).tolist())
                signature=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
            saved=[]
            for i,f in enumerate(data['frames']):
                c=f['coupled'];state=CoupledState(c['signature'],c['boundary_unknown'],tuple(PlasticState.from_dict(s) for s in c['plastic_states']),tuple(c['factors']))
                assert state.signature==signature and state.fingerprint()==c['fingerprint'] and len(state.factors)==i
                assert len(state.plastic_states)==offsets[-1] and all(s.step==i for s in state.plastic_states)
                if i:assert state.factors[:-1]==saved[-1].factors
                saved.append(state)
            srm=SRMState(data['signature'],tuple(SRMFrame(f['strength_factor'],f['kind'],s) for f,s in zip(data['frames'],saved)))
            if srm.fingerprint()!=data['fingerprint']:raise ValueError('SRM load or strength history fingerprint mismatch.')
            if args.reference_prefix:
                data['frames']=data['frames'][:len(reference)+1];saved=saved[:len(reference)+1]
            before=[s.fingerprint() for s in saved];mesh=Mesh(spec['vertices'],spec['elements'],2,2,model.get('integration'));owners=[]
            training=[]
            if args.support_samples:
                config=AdaptiveConfig();samples=[]
                for i,c in enumerate(cells):
                    train=_sample_cell(c,order=config.monitor_order)
                    audit=_sample_cell(c,count=config.audit_samples) if args.support_samples=='complete' else []
                    sample=list(train)+list(audit)
                    samples.extend(sample);owners.extend([i]*len(sample));training.extend([True]*len(train)+[False]*len(audit))
                queries=np.array(samples)
            else:
                for q in queries:
                    hits=[i for i,c in enumerate(cells) if np.max((q-c.vertices[0])@c.equations[:,:2].T+c.equations[:,2])<-1e-10*c.scale]
                    assert len(hits)==1;owners.append(hits[0])
            base=MCParameters(m['E'],m['nu'],m['c'],m['phi_deg'],m.get('psi_deg',0.));history=[PlasticState() for q in queries];evaluator=object.__new__(AdaptiveSolver);evaluator.policy=QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=200000 if args.support_samples else 2000000,batch_far_2d=bool(args.holdout or args.support_samples));maximum=0.
            with threadpool_limits(1):
                for step,(f,state) in enumerate(zip(data['frames'][1:],saved[1:]),1):
                    F=f['strength_factor'];phi=float(np.rad2deg(np.arctan(np.tan(np.deg2rad(m['phi_deg']))/F)))
                    psi=phi if model.get('diagnostic_flow')=='associated_reduced_phi' else m.get('psi_deg',0.)
                    par=MCParameters(m['E'],m['nu'],m['c']/F,phi,psi);sources=[]
                    polynomials=[]
                    for k,patch in enumerate(patches):
                        nodal=np.stack([base.elastic.stress(gps.plastic_strain) for gps in state.plastic_states[offsets[k]:offsets[k+1]]])
                        polynomial=patch.polynomial(nodal)
                        polynomials.append(polynomial)
                        if np.any(nodal):sources.append((patch.cell,polynomial))
                    mesh.plastic_sources=tuple(sources);u,t=decode(mesh,spec,f);mat=Material(E=m['E'],nu=m['nu'],gamma=m['gamma']*state.factor,dimension=2,state=model['state'],log_reference=m.get('log_reference',mesh.scale))
                    uv,stress,estimates=compact_fields(evaluator,queries,mesh,mat,u,t)
                    errors=[]
                    for number,(s,owner,estimate) in enumerate(zip(stress,owners,estimates)):
                        P=polynomials[owner].evaluate(queries[number:number+1])[0];strain=_elastic_strain(s+P,par.elastic);trial=integrate(strain[:2,:2],par,history[number],model['state']);history[number]=trial.state
                        scale=max(1.,par.c,np.linalg.norm(s));yield_error=max(0.,float(max(par.yield_normals@np.linalg.eigvalsh(s)[::-1]-par.intercept)));consistency=float(np.linalg.norm(trial.state.stress-s));uncertainty=max(np.linalg.norm(n) for n in par.yield_normals)*np.linalg.norm(estimate[2:]);error=float((max(yield_error,consistency)+uncertainty)/scale);errors.append(error);maximum=max(maximum,error)
                    frames.append(dict(step=step,strength_factor=F,gravity_load_factor=state.factor,relative_errors=errors,displacement=uv.tolist(),stress=stress.tolist(),independent_plastic_strain=[s.plastic_strain.tolist() for s in history]));write('frames.json',frames)
                    if max(errors)>.01 and not (args.holdout or args.support_samples):break
            assert before==[s.fingerprint() for s in saved]
            result=dict(status='SPATIAL_GATE_UNMET_WITNESS' if maximum>.01 else 'NO_VIOLATION_AT_SELECTED_POINTS',case=case,points=queries.tolist(),owner_cells=owners,maximum_relative_error=maximum,tolerance=.01,last_frame=frames[-1],replayed_frames=len(frames),complete_accepted_path_replayed=len(frames)==supplied_frames,parent_preserved=True,Fs=None,
                scope='Fixed off-node queries; includes domain Halton samples and four rings when holdout is enabled. Absence of a violation at these points is not a global certificate.')
            if args.support_samples:
                indicators=np.zeros(len(cells))
                maxima=np.max([f['relative_errors'] for f in frames],axis=0)
                np.maximum.at(indicators,owners,maxima)
                result.update(sample_set=args.support_samples,cell_indicators=indicators.tolist(),training_samples=sum(training),
                              independent_samples=len(training)-sum(training),maximum_training=float(maxima[training].max()),
                              maximum_independent=float(maxima[np.logical_not(training)].max()) if not all(training) else None)
        except Exception as exc:
            failed=True
            result=dict(status='WITNESS_UNDETERMINED',case=case,error_code=getattr(exc,'code',type(exc).__name__),traceback=traceback.format_exc(),Fs=None)
        result.update(srm_acceptance_schema=2,maximum_1_percent_role='diagnostic',Fs_acceptance='UNDETERMINED')
        result['seconds']=time.perf_counter()-start;write('report.json',result);write('provenance.json',dict(input_hashes=input_hashes,input_folder=str(folder),driver_LF_sha256=driver_hash,field_method='Certified Gauss/DE boundary fields; constant-source primitives or fresh surface quadrature for polynomial sources. Independent point histories start virgin.'))
        print(json.dumps({k:v for k,v in result.items() if k!='last_frame'}),flush=True)
    return int(failed)


if __name__=='__main__':raise SystemExit(main())
