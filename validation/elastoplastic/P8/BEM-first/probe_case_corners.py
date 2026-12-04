"""Independent full-path corner witnesses: a violation can disprove spatial PASS.

No selected-point success is promoted to a global spatial certificate. The
fixed geometry-based queries are distinct from all training material points.
"""
import copy,hashlib,json,sys,time,traceback
from pathlib import Path
REPO=Path(__file__).resolve().parents[4];sys.path.insert(0,str(REPO/'source/elastic_bem_unified'))
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.meshes import Mesh
from elasticbem.material import Material
from elasticbem.constitutive_mc import MCParameters,PlasticState,integrate
from elasticbem.elastoplastic import CoupledState,_elastic_strain
from elasticbem.plastic_support import SupportCell,PolynomialStress
from elasticbem.adaptive_support import AdaptiveSolver
from elasticbem.precision import QuadraturePolicy
from plot_cases import decode


def main():
    root=REPO/'validation/elastoplastic/P8/BEM-first';queries=np.array([[15.93,3.91],[16.07,3.91],[15.93,4.03]])
    for case in [1,2,3,4]:
        folder=root.parent/'Case3_typed_continuation' if case==3 else root/f'B1/Case{case}_aligned_h05';out=root/f'B1/Case{case}_corner_witness';out.mkdir(parents=True,exist_ok=True);start=time.perf_counter();frames=[]
        def write(name,data):(out/name).write_text(json.dumps(data,indent=2),encoding='utf-8',newline='\n')
        try:
            model=json.loads((folder/'input.json').read_text(encoding='utf-8'));data=json.loads((folder/'accepted.json').read_text(encoding='utf-8'));spec=model['regions'][0];m=spec['material']
            assert len(model['regions'])==1 and all(s.get('degree',0)==0 for s in spec['plastic_support']) and model.get('gravity_direction',[0.,-1.])==[0.,-1.]
            identity=copy.deepcopy(model);identity.pop('load_steps',None);identity.pop('nonlinear',None);signature=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
            saved=[]
            for i,f in enumerate(data['frames']):
                c=f['coupled'];state=CoupledState(c['signature'],c['boundary_unknown'],tuple(PlasticState.from_dict(s) for s in c['plastic_states']),tuple(c['factors']))
                assert state.signature==signature and state.fingerprint()==c['fingerprint'] and len(state.factors)==i
                if i:assert state.factors[:-1]==saved[-1].factors
                saved.append(state)
            before=[s.fingerprint() for s in saved];mesh=Mesh(spec['vertices'],spec['elements'],2,2,model.get('integration'));cells=[SupportCell(s['vertices']) for s in spec['plastic_support']];owners=[]
            for q in queries:
                hits=[i for i,c in enumerate(cells) if np.max((q-c.vertices[0])@c.equations[:,:2].T+c.equations[:,2])<-1e-10*c.scale]
                assert len(hits)==1;owners.append(hits[0])
            base=MCParameters(m['E'],m['nu'],m['c'],m['phi_deg'],m.get('psi_deg',0.));history=[PlasticState() for q in queries];evaluator=object.__new__(AdaptiveSolver);evaluator.policy=QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=2000000);maximum=0.
            with threadpool_limits(1):
                for step,(f,state) in enumerate(zip(data['frames'][1:],saved[1:]),1):
                    F=f['strength_factor'];par=MCParameters(m['E'],m['nu'],m['c']/F,float(np.rad2deg(np.arctan(np.tan(np.deg2rad(m['phi_deg']))/F))),m.get('psi_deg',0.));sources=[]
                    for cell,gps in zip(cells,state.plastic_states):
                        P=base.elastic.stress(gps.plastic_strain)
                        if np.any(P):sources.append((cell,PolynomialStress(cell.center,{(0,0):P})))
                    mesh.plastic_sources=tuple(sources);u,t=decode(mesh,spec,f);mat=Material(E=m['E'],nu=m['nu'],gamma=m['gamma']*state.factor,dimension=2,state=model['state'],log_reference=m.get('log_reference',1.))
                    uv,stress,reports=evaluator._constant_fields2d(queries,dict(mesh=mesh,mat=mat),u,t)
                    if not all(r['converged'] for r in reports):raise RuntimeError('Selected corner field quadrature was not certified.')
                    errors=[]
                    for number,(s,owner,report) in enumerate(zip(stress,owners,reports)):
                        P=base.elastic.stress(state.plastic_states[owner].plastic_strain);strain=_elastic_strain(s+P,par.elastic);trial=integrate(strain[:2,:2],par,history[number],model['state']);history[number]=trial.state
                        scale=max(1.,par.c,np.linalg.norm(s));yield_error=max(0.,float(max(par.yield_normals@np.linalg.eigvalsh(s)[::-1]-par.intercept)));consistency=float(np.linalg.norm(trial.state.stress-s));uncertainty=max(np.linalg.norm(n) for n in par.yield_normals)*np.linalg.norm(report['error_estimate'][2:]);error=float((max(yield_error,consistency)+uncertainty)/scale);errors.append(error);maximum=max(maximum,error)
                    frames.append(dict(step=step,strength_factor=F,gravity_load_factor=state.factor,relative_errors=errors,displacement=uv.tolist(),stress=stress.tolist(),independent_plastic_strain=[s.plastic_strain.tolist() for s in history]));write('frames.json',frames)
                    if max(errors)>.01:break
            assert before==[s.fingerprint() for s in saved]
            result=dict(status='SPATIAL_GATE_UNMET_WITNESS' if maximum>.01 else 'NO_VIOLATION_AT_SELECTED_POINTS',case=case,points=queries.tolist(),owner_cells=owners,maximum_relative_error=maximum,tolerance=.01,last_frame=frames[-1],replayed_frames=len(frames),complete_accepted_path_replayed=len(frames)==len(saved)-1,parent_preserved=True,Fs=None,
                scope='Three fixed geometry-based off-node queries near the concave corner. A certified violation disproves spatial PASS; absence of a violation at these points is not a global certificate.')
        except Exception as exc:result=dict(status='WITNESS_UNDETERMINED',case=case,error_code=getattr(exc,'code',type(exc).__name__),traceback=traceback.format_exc(),Fs=None)
        result['seconds']=time.perf_counter()-start;write('report.json',result);write('provenance.json',dict(input_hashes={n:hashlib.sha256((folder/n).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for n in ['input.json','accepted.json']},input_folder=str(folder),driver_LF_sha256=hashlib.sha256(Path(__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest(),field_method='Existing certified Gauss/DE boundary evaluation plus analytic constant sources with roundoff bounds; independent point histories start virgin.'))
        print(json.dumps({k:v for k,v in result.items() if k!='last_frame'}),flush=True)


if __name__=='__main__':main()
