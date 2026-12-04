"""Independent field and work recount from saved curved-cell histories."""
import argparse
import numpy as np
from verify_curved_sources import CurvedSector
from curved_pressure_control import correction
from cylinder_geometry_audit import OUT
from relocate_case3 import read,write
from compare_refinements import checked_state
from plot_cases import decode
from elasticbem.meshes import Mesh
from elasticbem.material import Material
from elasticbem.constitutive_mc import MCParameters,PlasticState
from elasticbem.plastic_support import PolynomialStress
from elasticbem.plastic_integrals import source_fields
from elasticbem.precision import fields,QuadraturePolicy
from elasticbem.benchmarks import cylinder_reference


def main(folder):
    model=read(folder/'input.json');saved=read(folder/'frames.json')['frames'];last=saved[-1]
    for i,frame in enumerate(saved):
        state=checked_state(frame)
        assert len(state.factors)==i
        if i:assert frame['factors'][:-1]==saved[i-1]['factors']
    spec=model['regions'][0];m=spec['material'];mesh=Mesh(spec['vertices'],spec['elements'],2,2)
    if model['state']!='plane_strain' or m['phi_deg']!=0 or m['psi_deg']!=0:
        raise ValueError('This closed-form recount requires plane strain and phi=psi=0.')
    mat=Material(m['E'],m['nu'],2,'plane_strain');par=MCParameters(m['E'],m['nu'],m['c'],0.,0.)
    cells=[CurvedSector(*s['curved_sector']) for s in spec['plastic_support']]
    states=[[PlasticState.from_dict(s) for s in f['plastic_states']] for f in saved]
    work=[float(sum(c.measure*np.sum(b.stress*(b.plastic_strain-a.plastic_strain)) for c,a,b in zip(cells,old,new))) for old,new in zip(states,states[1:])]
    report=read(folder/'report.json');np.testing.assert_allclose(work,report['work_increments'],rtol=1e-12,atol=1e-16)
    r,t=np.meshgrid([1.07,1.22,1.43,1.68,1.82],[.17,.38,.77,1.11,1.39],indexing='ij');r=r.ravel();t=t.ravel()
    er=np.c_[np.cos(t),np.sin(t)];et=np.c_[-er[:,1],er[:,0]];points=r[:,None]*er
    u,traction=decode(mesh,spec,dict(coupled=last))
    uv,stress,checks=fields(points,mesh,mat,u,traction,QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=2000000))
    nodal=np.zeros_like(mesh.x)
    for bc in spec['boundary_conditions']:
        for e in bc['elements']:
            rows=slice(3*e,3*(e+1));nodal[rows]=np.where(np.array(bc['type'])=='t',np.asarray(bc['values']),0.)
    factor=last['factors'][-1]
    for i,x in enumerate(points):
        value,_=correction(mesh,mat,x,nodal,True,pressure=model['normal_pressure'])
        uv[i]+=factor*value[:2];grad=value[2:].reshape(2,2);stress[i]+=factor*mat.stress((grad+grad.T)/2)
    for cell,state in zip(cells,states[-1]):
        P=par.elastic.stress(state.plastic_strain)
        if not np.any(P):continue
        field=source_fields(points,cell,PolynomialStress(cell.center,{(0,0):P}),mat)
        uv+=field.displacement;stress+=field.stress
    ref=cylinder_reference(r,model['normal_pressure']*factor,cohesion=m['c'],E=m['E'],nu=m['nu']);expected=np.zeros_like(stress)
    expected[:,:2,:2]=ref['radial_stress'][:,None,None]*er[:,:,None]*er[:,None,:]+ref['hoop_stress'][:,None,None]*et[:,:,None]*et[:,None,:]
    expected[:,2,2]=ref['axial_stress'];eu=ref['radial_displacement'][:,None]*er
    rp=ref['plastic_radius'];reference_work=2*np.pi*m['c']**2*(1-m['nu']**2)/m['E']*(rp**2*np.log(rp)-(rp**2-1)/2)
    active=[c for c,s in zip(cells,states[-1]) if s.equivalent_plastic_strain>1e-14]
    front=max((np.linalg.norm(c.vertices,axis=1).max() for c in active),default=1.)
    write(folder/'field_samples.json',dict(points=points.tolist(),u=uv.tolist(),stress=stress.tolist(),expected_stress=expected.tolist(),expected_u=eu.tolist(),quadrature=checks))
    write(folder/'independent_recount.json',dict(accepted_factors=last['factors'],stress_relative=float(np.linalg.norm(stress-expected)/np.linalg.norm(expected)),
        displacement_relative=float(np.linalg.norm(uv-eu)/np.linalg.norm(eu)),cumulative_work=sum(work),reference_work=reference_work,
        work_relative=None if reference_work==0 else abs(sum(work)-reference_work)/reference_work,
        front=front,reference_front=rp,front_relative=abs(front-rp)/rp,all_field_quadratures_converged=all(c['converged'] for c in checks)))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    parser=argparse.ArgumentParser();parser.add_argument('--folder',type=str,required=True);args=parser.parse_args()
    with threadpool_limits(1):main(OUT/args.folder)
