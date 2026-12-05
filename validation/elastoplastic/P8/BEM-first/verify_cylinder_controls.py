"""Saved elastic pressure controls, force checks, and independent linearity."""
import numpy as np
from cylinder_geometry_audit import OUT
from relocate_case3 import read,write,digest
from curved_pressure_control import correction
from elasticbem.meshes import Mesh
from elasticbem.material import Material


def main():
    baseline=OUT/'C2/quadratic_exact_pressure_a40_axis0.02'
    reference=read(baseline/'field_samples.json');rows=[]
    for suffix,p in (('_p1',1.),('_p7.5',7.5)):
        folder=baseline.with_name(baseline.name+suffix);data=read(folder/'field_samples.json');report=read(folder/'report.json')
        assert reference['points']==data['points'][:25]
        errors={}
        for key in ('u','stress'):
            first=np.array(reference[key])/5.;second=np.array(data[key][:25])/p
            error=float(np.linalg.norm(first-second)/np.linalg.norm(first));assert error<1e-10
            errors[key]=error
        assert report['force_relative']<=1e-7 and report['all_field_quadratures_converged']
        rows.append(dict(pressure=p,normalized_field_difference=errors,force_relative=report['force_relative'],input_hash=digest(folder/'input.json')))
    old=read(OUT/'C0/old40/report.json');accurate=read(OUT/'C0/old40-accurate/report.json')
    assert old['force']>1e-7 and accurate['force']>1e-7
    assert abs(old['force']-accurate['force'])<1e-12
    folder=baseline.with_name('quadratic_exact_pressure_a32_axis0.02')
    model=read(folder/'input.json');spec=model['regions'][0];mesh=Mesh(spec['vertices'],spec['elements'],2,2)
    mat=Material(spec['material']['E'],spec['material']['nu'],2,'plane_strain')
    field=read(folder/'field_samples.json');nodal=np.zeros_like(mesh.x)
    for bc in spec['boundary_conditions']:
        if bc['type']==['t','t']:
            for e in bc['elements']:nodal[3*e:3*(e+1)]=bc['values']
    quadrature=[]
    for index in (0,24,25,59):
        point=np.array(field['points'][index]);a,ea=correction(mesh,mat,point,nodal,True)
        b,eb=correction(mesh,mat,point,nodal,True,epsabs=1e-14)
        error=float(np.linalg.norm(a-b));assert error<1e-12
        quadrature.append(dict(point=point.tolist(),difference=error,estimates=[ea,eb]))
    write(OUT/'C2/post_trial_regression.json',dict(status='PASS',pressure_linearity=rows,
        pressure_correction_refinement=quadrature,old_chord_force_unmet_preserved=True,
        interpretation='Elastic controls and correction regression only; nonlinear refinement and P8 acceptance are separate.'))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
