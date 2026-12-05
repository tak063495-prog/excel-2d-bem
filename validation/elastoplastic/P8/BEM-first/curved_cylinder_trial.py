"""Experimental virgin P0 curved-cell elastoplastic cylinder with normal pressure."""
import argparse
import copy
import time
import numpy as np
from verify_curved_sources import CurvedSector
from cylinder_geometry_audit import OUT,group
from curved_pressure_control import correction
from curved_source_matrices import matrices
from relocate_case3 import read,write,digest,solver_provenance
from pathlib import Path
from elasticbem.meshes import Mesh
from elasticbem.benchmark_problem import BenchmarkProblem
from elasticbem.elastoplastic import DenseElastoplasticProblem
from elasticbem.plastic_integrals import source_displacement,source_fields
from elasticbem.precision import fields,QuadraturePolicy
from elasticbem.benchmark_history import plastic_work_increment
from compare_refinements import checked_state,physical
from curved_actual_sources import evaluate as actual_source
from curved_pressure_batch import evaluate as pressure_evaluate
from mapped_curved_sources import load_sector


def model_for(angular,rings,axis_h,inner_rings=None,axis_radii=None,axis_min_subdivisions=1):
    if type(angular) is not int or angular<2 or type(rings) is not int or rings<1 or not np.isfinite(axis_h) or axis_h<=0:
        raise ValueError('Angular>=2, radial>=1 and positive symmetry-edge length required.')
    angles=np.linspace(0,np.pi/2,angular+1);radii=np.linspace(1.,2.,rings+1)
    if inner_rings is not None:
        if type(inner_rings) is not int or not 1<=inner_rings<rings:
            raise ValueError('Band grid requires 1 <= inner rings < total rings.')
        radii=np.r_[np.linspace(1.,1.25,inner_rings+1),np.linspace(1.25,2.,rings-inner_rings+1)[1:]]
    axis=np.asarray(radii if axis_radii is None else axis_radii,float)
    if axis.ndim!=1 or len(axis)<2 or not np.isfinite(axis).all() or axis[0]!=1. or axis[-1]!=2. or np.any(np.diff(axis)<=0):
        raise ValueError('Symmetry-edge radial interfaces must strictly partition [1,2].')
    if type(axis_min_subdivisions) is not int or axis_min_subdivisions<1:raise ValueError('Positive integer axis subdivisions required.')
    vertices=[];elements=[];conditions=[]
    def add(y,kind):
        start=len(vertices);vertices.extend(y);elements.append([start,start+1,start+2])
        conditions.append(dict(elements=[len(elements)-1],type=kind,values=[0.,0.]))
    for a,b in zip(axis,axis[1:]):
        n=max(axis_min_subdivisions,int(np.ceil(3*(b-a)/axis_h)));t=np.linspace(0,1,n+1);t=t**3/(t**3+(1-t)**3);r=a+(b-a)*t
        for lo,hi in zip(r,r[1:]):add([[lo,0.],[(lo+hi)/2,0.],[hi,0.]],['t','u'])
    for lo,hi in zip(angles,angles[1:]):add((2*np.c_[np.cos([lo,(lo+hi)/2,hi]),np.sin([lo,(lo+hi)/2,hi])]).tolist(),['t','t'])
    for a,b in zip(axis[::-1],axis[-2::-1]):
        n=max(axis_min_subdivisions,int(np.ceil(3*(a-b)/axis_h)));t=np.linspace(0,1,n+1);t=t**3/(t**3+(1-t)**3);r=a+(b-a)*t
        for lo,hi in zip(r,r[1:]):add([[0.,lo],[0.,(lo+hi)/2],[0.,hi]],['u','t'])
    for hi,lo in zip(angles[:0:-1],angles[-2::-1]):add(np.c_[np.cos([hi,(lo+hi)/2,lo]),np.sin([hi,(lo+hi)/2,lo])].tolist(),['t','t'])
    unique={};nodes=[];mapping=[]
    for v in vertices:
        key=tuple(np.round(v,14))
        if key not in unique:unique[key]=len(nodes);nodes.append(v)
        mapping.append(unique[key])
    elements=[[mapping[i] for i in e] for e in elements];mesh=Mesh(nodes,elements,2,2)
    for bc in conditions:
        e=bc['elements'][0]
        if group(mesh,e)=='inner':bc['values']=(-10.*mesh.normal[e*3:(e+1)*3]).tolist()
    supports=[];area=0.
    for lo,hi in zip(angles,angles[1:]):
        for a,b in zip(radii,radii[1:]):
            cell=CurvedSector(a,b,lo,hi);area+=cell.measure
            supports.append(dict(vertices=cell.vertices[:4].tolist(),curved_sector=[float(a),float(b),float(lo),float(hi)]))
    s,w=mesh.regular_rule(48);boundary_area=sum(.5*float((w*mesh.geometry(e,s)[1])@np.sum(mesh.geometry(e,s)[0]*mesh.geometry(e,s)[2],axis=1)) for e in range(mesh.ne))
    np.testing.assert_allclose(area,boundary_area,atol=1e-11,rtol=1e-12)
    return dict(dimension=2,state='plane_strain',normal_pressure=10.,curved_cell_scheme=1,
        regions=[dict(name='cylinder',vertices=nodes,elements=elements,element_order=2,boundary_conditions=conditions,
          material=dict(model='mohr_coulomb',E=30000.,nu=.3,c=10.,phi_deg=0.,psi_deg=0.),plastic_support=supports)],
        solver=dict(backend='dense'),nonlinear=dict(method='reduced_lu',max_unknowns=6000))


class CurvedProblem(BenchmarkProblem):
    def __init__(self,model,actual_batch=False,pressure_batch=False):
        if type(actual_batch) is not bool or type(pressure_batch) is not bool:raise ValueError('Batching flags must be boolean.')
        self.actual_batch=actual_batch;self.pressure_batch=pressure_batch
        mapped=any('direction_segments' in s for r in model.get('regions',[]) for s in r.get('plastic_support',[]))
        if mapped and model.get('curved_cell_scheme')!=2:raise ValueError('Mapped source input requires curved scheme 2.')
        if model.get('curved_cell_scheme') not in (1,2):raise ValueError('Unsupported curved source scheme.')
        if model.get('solver',{}).get('backend','dense')!='dense':raise ValueError('Curved prototype currently requires Dense.')
        if model.get('dimension')!=2 or model.get('state')!='plane_strain' or len(model.get('regions',[]))!=1 or model.get('interfaces'):
            raise ValueError('Curved cylinder prototype requires one plane-strain region.')
        if model['regions'][0].get('element_order')!=2:
            raise ValueError('Curved cylinder prototype requires quadratic boundary elements.')
        if model.get('nonlinear',{}).get('method')!='reduced_lu' or model['regions'][0]['material'].get('gamma',0.)!=0.:
            raise ValueError('Initial curved prototype requires reduced LU and zero body weight.')
        pressure=model.get('normal_pressure')
        if isinstance(pressure,bool) or not isinstance(pressure,(int,float)) or not np.isfinite(pressure) or pressure<=0:
            raise ValueError('Positive finite normal pressure required.')
        super().__init__(model)
    def _support_cells(self,r,supports):
        bounds=[tuple(s['curved_sector']) for s in supports]
        radii=sorted({v for a,b,_,_ in bounds for v in (a,b)})
        angles=sorted({v for _,_,a,b in bounds for v in (a,b)})
        expected={(a,b,lo,hi) for a,b in zip(radii,radii[1:]) for lo,hi in zip(angles,angles[1:])}
        if len(bounds)!=len(expected) or set(bounds)!=expected or angles[0]!=0 or angles[-1]!=np.pi/2:
            raise ValueError('Curved supports must completely tile one quarter-annulus without overlaps.')
        cells=[load_sector(spec) for spec in supports]
        directions={}
        for cell in cells:
            key=(cell.lo,cell.hi)
            pieces=getattr(cell,'direction_segments',[(cell.lo,cell.hi,getattr(cell,'direction_controls',None))])
            signature=[(lo,hi,np.asarray(g).tolist()) for lo,hi,g in pieces]
            if key in directions and signature!=directions[key]:
                raise ValueError('All radial layers must share identical angular geometry.')
            directions[key]=signature
        ordered=[directions[key] for key in sorted(directions)]
        for left,right in zip(ordered,ordered[1:]):
            if np.linalg.norm(np.asarray(left[-1][2][-1])-right[0][2][0])>1e-12:
                raise ValueError('Adjacent angular supports must share identical ray geometry.')
        for spec,cell in zip(supports,cells):np.testing.assert_allclose(spec['vertices'],cell.vertices[:4],rtol=0.,atol=1e-12*cell.scale)
        mesh=r['mesh'];s,w=mesh.regular_rule(48)
        area=sum(.5*float((w*mesh.geometry(e,s)[1])@np.sum(mesh.geometry(e,s)[0]*mesh.geometry(e,s)[2],axis=1)) for e in range(mesh.ne))
        if abs(sum(c.measure for c in cells)-area)>1e-10*area:raise ValueError('Curved support and host areas differ.')
        outer={};inner={}
        for (a,b,lo,hi),cell in zip(bounds,cells):
            if b==radii[-1]:outer[(lo,hi)]=cell
            if a==radii[0]:inner[(lo,hi)]=cell
        for e in range(mesh.ne):
            kind=group(mesh,e)
            rows=slice(3*e,3*(e+1));mask=r['mask'][rows];values=r['values'][rows]
            expected_mask=[False,True] if kind=='horizontal_symmetry' else [True,False] if kind=='vertical_symmetry' else [False,False]
            expected_values=-self.model['normal_pressure']*mesh.normal[rows] if kind=='inner' else np.zeros((3,2))
            if not np.all(mask==expected_mask) or not np.allclose(values,expected_values,rtol=1e-12,atol=1e-12):
                raise ValueError('Boundary conditions differ from normal pressure and symmetry constraints.')
            if kind in ('inner','outer'):
                for point in mesh.geometry(e,np.array([[-1.],[0.],[1.]]))[0]:
                    theta=np.arctan2(point[1],point[0]);candidates=inner if kind=='inner' else outer
                    distances=[]
                    for (lo,hi),cell in candidates.items():
                        if lo-1e-12<=theta<=hi+1e-12:
                            edges=getattr(cell,'inner_edges' if kind=='inner' else 'outer_edges',[3 if kind=='inner' else 1])
                            distances.extend(cell.mesh.closest(edge,point)[1] for edge in edges)
                    distance=min(distances,default=np.inf)
                    if distance>1e-10*mesh.scale:raise ValueError('Curved exterior and source-cell interfaces disagree.')
        return cells
    def _cell_points(self,ids):return np.array([self.bindings[i][1].center for i in ids])
    def _assemble_sources(self):
        self.Q=np.zeros((self.n,self.np));self.R=np.zeros((self.ne,self.np));r=self.regions[0]
        boundary=r['mesh'].x;points=self._cell_points(self.region_cells[0]);self.curved_map_reports=[]
        for i,(_,cell,_) in enumerate(self.bindings):
            u,_,qu=matrices(boundary,cell,r['mat']);_,eps,qe=matrices(points,cell,r['mat'],True)
            self.Q[:,i*4:(i+1)*4]=u.reshape(-1,4)/self.length
            self.R[:,i*4:(i+1)*4]=eps[:,[0,1,0],[0,1,1],:].reshape(-1,4)
            self.curved_map_reports.append(dict(source=i,displacement=qu,strain=qe))
    def _assemble(self):
        super()._assemble();r=self.regions[0];mesh=r['mesh']
        self.pressure_boundary=self._pressure_values(mesh.x)
        self.b=self.b+self.pressure_boundary.ravel()/self.length
        for i,value in enumerate(self._pressure_values(self._cell_points(self.region_cells[0]),True)):
            grad=value[2:].reshape(2,2);eps=(grad+grad.T)/2
            self.known_strain[i*3:(i+1)*3]+=eps[[0,1,0],[0,1,1]]
        self.zb=self.elastic_inverse(self.b,1e-13);self.epsilon_elastic=self.L@self.zb+self.known_strain
        self.boundary_bundle=None
    def _pressure_values(self,points,interior=False):
        mesh=self.regions[0]['mesh'];mat=self.regions[0]['mat'];p=self.model['normal_pressure']
        if self.pressure_batch:
            return np.concatenate([pressure_evaluate(points[i:i+256],mesh,mat,self.t0[0],interior,p)[0] for i in range(0,len(points),256)])
        return np.array([correction(mesh,mat,x,self.t0[0],interior,pressure=p)[0] for x in points])
    def _certify_source_displacement(self,points,cell,P,mat):
        return actual_source(points,cell,P,mat)[0] if self.actual_batch else source_displacement(points,cell,P,mat)[0]
    def _certify_source_stress(self,points,cell,P,mat):
        return actual_source(points,cell,P,mat,True)[1] if self.actual_batch else source_fields(points,cell,P,mat).stress
    def _certify_boundary_fields(self,points,mesh,mat,u,t):
        uv,stress,reports=fields(points,mesh,mat,u,t,QuadraturePolicy(batch_far_2d=self.actual_batch))
        for i,value in enumerate(self._pressure_values(points,True)):
            uv[i]+=self._pressure_factor*value[:2];grad=value[2:].reshape(2,2)
            stress[i]+=self._pressure_factor*mat.stress((grad+grad.T)/2)
        return uv,stress,reports
    def certify(self,state):
        self._pressure_factor=state.factor
        try:checks=DenseElastoplasticProblem.certify(self,state)
        finally:del self._pressure_factor
        r=self.regions[0];mesh=r['mesh'];mat=r['mat'];u,t=self.boundary_fields(state)
        Hu=r['op'].apply(np.zeros_like(t[0]),u[0]);minusGt=r['op'].apply(-t[0],np.zeros_like(u[0]))-state.factor*self.pressure_boundary
        source=np.zeros_like(mesh.x)
        for cell,P in self.sources(state,0):source+=self._certify_source_displacement(mesh.x,cell,P,mat)
        scale=max(np.linalg.norm(Hu)+np.linalg.norm(minusGt)+np.linalg.norm(source),self.length*1e-12)
        checks['boundary_residual']=float(np.linalg.norm(Hu+minusGt-source)/scale)
        s,w=mesh.regular_rule(64);force=np.zeros(2);denominator=0.
        for e in range(mesh.ne):
            _,j,n=mesh.geometry(e,s)
            tr=-self.model['normal_pressure']*state.factor*n if group(mesh,e)=='inner' else mesh.shape(s)@t[0][e*3:(e+1)*3]
            force+=(w*j)@tr;denominator+=float((w*j)@np.linalg.norm(tr,axis=1))
        checks.update(relative_force_imbalance=float(np.linalg.norm(force)/max(denominator,1e-12)),force_imbalance_kN=force.tolist(),
                      source_evaluation='Fresh curved-cell boundary integrals and pointwise normal-pressure correction')
        return checks


def run(angular,rings,large_step=False,inner_rings=None,boundary_template=None,resume=False,actual_batch=False,tag=None,pressure_batch=False,model_override=None):
    if model_override is not None and (resume or boundary_template is not None):
        raise ValueError('An explicit factor-study model requires a virgin run without a boundary template.')
    suffix='' if inner_rings is None else f'_band{inner_rings}'
    if boundary_template is not None:suffix+='_fixed_boundary'
    if tag is not None:
        if not tag.isidentifier():raise ValueError('A plain trial tag is required.')
        suffix+='_'+tag
    out=OUT/f'C3/nonlinear_a{angular}_r{rings}{suffix}'
    if resume:
        if (out/'report.json').exists():raise FileExistsError('Completed or failed trials are not overwritten.')
        model=read(out/'input.json')
    else:
        out.mkdir(parents=True,exist_ok=False)
        model=copy.deepcopy(model_override) if model_override is not None else model_for(angular,rings,.05,inner_rings)
    start=time.perf_counter()
    if boundary_template is not None and not resume:
        frozen=read(boundary_template)
        if frozen.get('curved_cell_scheme')!=1 or len(frozen.get('regions',[]))!=1:
            raise ValueError('A curved cylinder boundary template is required.')
        source=copy.deepcopy(frozen['regions'][0]);source.pop('plastic_support')
        if source['material']!=model['regions'][0]['material'] or frozen['normal_pressure']!=model['normal_pressure']:
            raise ValueError('Material and pressure must stay fixed in a radial comparison.')
        source['plastic_support']=model['regions'][0]['plastic_support'];model['regions'][0]=source
        model['frozen_boundary_input_sha256']=digest(boundary_template)
    if not resume:write(out/'input.json',model)
    provenance=solver_provenance(__file__)
    provenance['experimental_helper_LF_sha256']={p.name:digest(p) for p in Path(__file__).parent.glob('*curved*.py')}
    provenance['fresh_actual_source_batch']=actual_batch
    provenance['fresh_pressure_batch']=pressure_batch
    write(out/('resume_provenance.json' if resume else 'provenance.json'),provenance)
    if model_override is not None:
        archived=out/'execution_sources';archived.mkdir()
        for source in Path(__file__).parent.glob('*curved*.py'):
            (archived/source.name).write_bytes(source.read_bytes())
        write(archived/'manifest.json',{p.name:digest(p) for p in archived.glob('*.py')})
    problem=CurvedProblem(model,actual_batch,pressure_batch);a=problem.initial_state();states=[a];steps=[];work=[];failure=None
    write(out/('resume_curved_map_reports.json' if resume else 'curved_map_reports.json'),problem.curved_map_reports)
    print('assembled',problem.n,problem.m,flush=True)
    cells=[c for _,c,_ in problem.bindings]
    if resume:
        states=[checked_state(f) for f in read(out/'frames.json')['frames']];steps=read(out/'physical.json');physical(steps)
        assert len(states)==len(steps)+1 and all(s.signature==problem.signature for s in states)
        assert all(b.factors[:-1]==a.factors for a,b in zip(states,states[1:]))
        a=problem.restore(states[-1].to_dict())
        work=[plastic_work_increment(cells,x.plastic_states,y.plastic_states) for x,y in zip(states,states[1:])]
    for f in (.5,.75,.9,1.)[len(steps):]:
        before=a.fingerprint()
        try:
            t=problem.trial(f,a);b=problem.commit(a,t);work.append(plastic_work_increment(cells,a.plastic_states,b.plastic_states));a=b
            states.append(a);steps.append(t.report);write(out/'frames.json',dict(version=1,frames=[s.to_dict() for s in states]));write(out/'physical.json',steps)
            print(f,'ACCEPTED',flush=True)
        except Exception as exc:
            assert before==a.fingerprint();failure=dict(factor=f,code=getattr(exc,'code',type(exc).__name__),error=str(exc),detail=getattr(exc,'report',{}),parent_preserved=True);break
    large=None
    if failure is None and large_step:
        before=states[1].fingerprint()
        try:
            trial=problem.trial(1.,states[1]);candidate=problem.commit(states[1],trial)
            total=work[0]+plastic_work_increment(cells,states[1].plastic_states,candidate.plastic_states)
            large=dict(physical=trial.report,cumulative_work=total,relative_work_difference=abs(total-sum(work))/max(abs(sum(work)),1e-30))
            write(out/'large_increment_accepted.json',candidate.to_dict())
        except Exception as exc:
            assert before==states[1].fingerprint()
            large=dict(status='UNDETERMINED',code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),parent_preserved=True)
    write(out/'report.json',dict(status='ACCEPTED_PATH' if failure is None else 'UNDETERMINED',failure=failure,accepted=len(steps),large_increment=large,
        cumulative_work=sum(work),work_increments=work,seconds=time.perf_counter()-start,scope='Curved P0 prototype; theory errors and full refinement gates remain separate.'))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    parser=argparse.ArgumentParser();parser.add_argument('--angular',type=int,default=8);parser.add_argument('--rings',type=int,default=4);parser.add_argument('--large-step',action='store_true');parser.add_argument('--inner-rings',type=int);parser.add_argument('--boundary-template',type=Path);parser.add_argument('--resume',action='store_true');parser.add_argument('--actual-batch',action='store_true');parser.add_argument('--pressure-batch',action='store_true');parser.add_argument('--tag');args=parser.parse_args()
    with threadpool_limits(1):run(args.angular,args.rings,args.large_step,args.inner_rings,args.boundary_template,args.resume,args.actual_batch,args.tag,args.pressure_batch)
