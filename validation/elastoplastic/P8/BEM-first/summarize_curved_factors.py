"""Recount complete cylinder factor evidence; missing checks never become PASS."""
import argparse
import copy
import hashlib
import json
import numpy as np
from relocate_case3 import read,write,digest,HERE,ROOT
from cylinder_geometry_audit import OUT,group
from compare_refinements import checked_state,physical
from plot_cases import decode
from elasticbem.meshes import Mesh
from elasticbem.acceptance_v3 import assess_cylinder
from complete_curved_studies import BASE,R20,R28,G16,G32,G64,SAMPLES,angular_names


ABASE,A32,A48=angular_names()
FAMILIES=dict(radial=[R20,BASE,R28],angular=[ABASE,A32,A48],geometry=[G16,G32,G64])


def sample(family,order):return SAMPLES/f'curved_factor_{family}_q{order}.json'


def find_area(name,family,order):
    points=read(sample(family,order));folder=OUT/'C3'/name
    for report in sorted(folder.glob('area_*/report.json')):
        data=read(report.parent/'fields.json')
        if data['points']==points['points'] and data['weights']==points['weights']:return report.parent
    return None


def recount(audit):
    data=read(audit/'fields.json');report=read(audit/'report.json');folder=audit.parent
    assert report['input_hash']==digest(folder/'input.json') and report['history_hash']==digest(folder/'frames.json')
    w=np.array(data['weights']);assert min(w)>0 and np.isfinite(w).all() and np.isclose(sum(w),3*np.pi/4,rtol=1e-13)
    assert report['scalar_oracle_stress_absolute_difference']<1e-6
    correction=audit/'execution_provenance_correction.json'
    if correction.exists():
        recorded=read(correction)
        assert recorded['status']=='LAUNCHED_SOURCE_SNAPSHOT_RECONSTRUCTED'
        assert all(digest(audit/'execution_sources_launched'/name)==value for name,value in recorded['helper_LF_sha256'].items())
    else:
        recorded=read(audit/'provenance.json')
        if recorded.get('capture_timing')=='Before field evaluation; exact helper copies retained.':
            assert all(digest(audit/'execution_sources'/name)==value for name,value in recorded['helper_LF_sha256'].items())
    result={}
    for key,metric,floor in [('stress','stress_L2',1.),('u','displacement_L2',1e-12)]:
        x=np.asarray(data[key]).reshape(len(w),-1);ref=np.asarray(data['expected_'+key]).reshape(len(w),-1)
        assert np.isfinite(x).all() and np.isfinite(ref).all()
        ratio=np.sqrt(w@np.sum((x-ref)**2,axis=1))/max(np.sqrt(w@np.sum(ref**2,axis=1)),floor*np.sqrt(sum(w)))
        np.testing.assert_allclose(ratio,report[metric],rtol=2e-12,atol=1e-14);result[metric]=float(ratio)
    result.update(audit=audit.relative_to(HERE).as_posix(),report_hash=digest(audit/'report.json'),fields_hash=digest(audit/'fields.json'))
    return result


def compare(a,b):
    x,y=read(a/'fields.json'),read(b/'fields.json');assert x['points']==y['points'] and x['weights']==y['weights']
    w=np.asarray(x['weights']);result={}
    for key in ('stress','u'):
        left=np.asarray(x[key]).reshape(len(w),-1);right=np.asarray(y[key]).reshape(len(w),-1)
        result[key]=float(np.sqrt(w@np.sum((left-right)**2,axis=1))/np.sqrt(w@np.sum(right**2,axis=1)))
    wa,wb=[read(p.parent/'independent_work_recount.json') for p in (a,b)]
    result['work']=abs(wa['cumulative_work']-wb['cumulative_work'])/abs(wb['cumulative_work'])
    result['radius']=abs(wa['front']-wb['front'])/wb['front']
    return result


def history(name):
    folder=OUT/'C3'/name;model=read(folder/'input.json');report=read(folder/'report.json');spec=model['regions'][0]
    assert report['status']=='ACCEPTED_PATH' and report['accepted']==4 and report['failure'] is None
    if '_factor_' in name:
        frozen=OUT/'C3/frozen_factors'/(name.split('_factor_',1)[1]+'.json')
        assert digest(folder/'input.json')==digest(frozen),'Actual factor trial differs from its frozen model.'
    if name.endswith('_fixed_boundary_arc12'):
        assert digest(folder/'input.json')==digest(OUT/'C3/frozen_factors/angular16arc12.json')
    states=read(folder/'frames.json')['frames'];assert [checked_state(f).factors for f in states]==[(),(.5,),(.5,.75),(.5,.75,.9),(.5,.75,.9,1.)]
    identity=copy.deepcopy(model);identity.pop('load_steps',None);identity.pop('nonlinear',None)
    signature=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    assert all(f['signature']==signature and len(f['plastic_states'])==len(spec['plastic_support']) for f in states)
    assert not np.any([s['plastic_strain'] for s in states[0]['plastic_states']])
    assert not np.any(states[0]['boundary_unknown']) and not np.any([s['stress'] for s in states[0]['plastic_states']])
    material=spec['material']
    assert model['state']=='plane_strain' and material['phi_deg']==material['psi_deg']==material.get('gamma',0.)==0.
    expected=dict(model='mohr_coulomb',E=30000.,nu=.3,c=10.,phi_deg=0.,psi_deg=0.)
    normalized={k:v for k,v in material.items() if k!='gamma'}
    assert normalized==expected and model['dimension']==2 and len(model['regions'])==1 and model['normal_pressure']==10.
    assert all(b['factors'][:-1]==a['factors'] and a['signature']==b['signature'] for a,b in zip(states,states[1:]))
    work=read(folder/'independent_work_recount.json');assert work['input_hash']==digest(folder/'input.json') and work['history_hash']==digest(folder/'frames.json')
    assert work['increment_sensitivity']<=.02
    checks=physical(read(folder/'physical.json')+[report['large_increment']['physical']])
    mesh=Mesh(spec['vertices'],spec['elements'],2,2);forces=[]
    large=read(folder/'large_increment_accepted.json');checked_state(large)
    assert large['signature']==signature and large['factors']==[.5,1.]
    for frame in states[1:]+[large]:
        _,t=decode(mesh,spec,dict(coupled=frame));values=[]
        for order in (64,96):
            s,w=mesh.regular_rule(order);force=np.zeros(2);scale=0.
            for e in range(mesh.ne):
                _,j,n=mesh.geometry(e,s)
                traction=-model['normal_pressure']*frame['factors'][-1]*n if group(mesh,e)=='inner' else mesh.shape(s)@t[3*e:3*(e+1)]
                force+=(w*j)@traction;scale+=float((w*j)@np.linalg.norm(traction,axis=1))
            values.append((force,scale))
        np.testing.assert_allclose(values[0][0],values[1][0],rtol=0.,atol=1e-10)
        relative=float(np.linalg.norm(values[-1][0])/values[-1][1]);assert relative<=1e-7
        forces.append(dict(factors=frame['factors'],force_kN=values[-1][0].tolist(),denominator_kN=values[-1][1],relative=relative))
    return dict(name=name,work=work,strict=checks,independent_force=forces)


def diagnose(audit):
    data=read(audit/'fields.json');x=np.array(data['stress']);ref=np.array(data['expected_stress']);p=np.array(data['points']);w=np.array(data['weights'])
    error=np.linalg.norm(x-ref,axis=(1,2))/np.maximum(1.,np.linalg.norm(ref,axis=(1,2)));r=np.linalg.norm(p,axis=1)
    principal=np.linalg.eigvalsh(x);excess=np.maximum(0.,principal[:,-1]-principal[:,0]-20.)
    index=int(np.argmax(error));strata=[]
    for lo,hi in [(1.,1.05),(1.05,1.15),(1.15,1.25),(1.25,1.5),(1.5,2.)]:
        mask=(r>=lo)&(r<hi)
        if mask.any():strata.append(dict(r_min=lo,r_max=hi,area=float(w[mask].sum()),maximum_relative=float(error[mask].max()),
            weighted_RMS=float(np.sqrt(np.average(error[mask]**2,weights=w[mask])))))
    return dict(maximum_relative=float(error[index]),maximum_point=p[index].tolist(),
        weighted_area_fraction_over_2percent=float(w[error>.02].sum()/w.sum()),
        weighted_area_fraction_over_5percent=float(w[error>.05].sum()/w.sum()),maximum_yield_excess_kPa=float(excess.max()),strata=strata)


def main(require_complete):
    missing=[];areas={};quad={}
    for family,names in FAMILIES.items():
        for name in names:
            path=find_area(name,family,3)
            if path is None:missing.append((name,family,3))
            else:areas[(name,family,3)]=path
        for name in ([names[-1],BASE] if family=='radial' else [names[-1]]):
            for q in (2,3,4):
                path=find_area(name,family,q)
                if path is None:missing.append((name,family,q))
                else:areas[(name,family,q)]=path
    for name in (BASE,ABASE,R28,A48,G64):
        if not (OUT/'C3'/name/'independent_recount.json').exists():missing.append((name,'independent25',None))
    if missing:
        write(SAMPLES/'curved_factor_progress.json',dict(status='UNDETERMINED',missing=missing,release_authorized=False))
        print('Missing evidence',len(missing),missing,flush=True)
        if require_complete:raise RuntimeError('Required cylinder evidence is incomplete.')
        return
    policy=read(ROOT/'docs/elastoplastic_bem/p8_p19_validation_policy_v3.json');contract=read(SAMPLES/'curved_study_contract.json')
    input_regression=read(OUT/'C3/factor_input_regression.json')
    assert input_regression['status']=='PASS' and input_regression['manifest_hash']==digest(OUT/'C3/frozen_factors/manifest.json')
    assert input_regression['source_hash']==digest(HERE/'verify_curved_factor_inputs.py')
    hist={n:history(n) for n in sorted(set(sum(FAMILIES.values(),[])))};studies=[];differences=[]
    refinement_review_path=SAMPLES/'curved_refinement_review.json'
    refinement_review=read(refinement_review_path) if refinement_review_path.exists() else {}
    for family,names in FAMILIES.items():
        metrics=[recount(areas[(n,family,3)]) for n in names];pairs=[compare(areas[(a,family,3)],areas[(b,family,3)]) for a,b in zip(names,names[1:])]
        vectors=[[v[k] for v in metrics] for k in ('stress_L2','displacement_L2')]
        vectors.extend([[hist[n]['work'][k] for n in names] for k in ('cumulative_work','front')])
        nonmonotonic=any(np.diff(v)[0]*np.diff(v)[1]<-1e-20 for v in vectors)
        review=refinement_review.get(family,{})
        bindings=dict(field_hashes=[m['fields_hash'] for m in metrics],
            work_hashes=[digest(OUT/'C3'/n/'independent_work_recount.json') for n in names])
        reviewed=all(review.get(k)==v for k,v in bindings.items()) and review.get('reviewed') is True and bool(review.get('rationale'))
        study=dict(factor=family,levels=names,factor_separation_verified=True,nonmonotonic=nonmonotonic,
            additional_error_assessment=reviewed,review_bindings=bindings,outputs=metrics,pairwise_response_differences=pairs,
            explanation='Exact-reference errors, all adjacent field/work/radius differences and quadrature uncertainty retained. No fitted order, extrapolation or GCI for a nonmonotonic output.')
        studies.append(study);differences.extend(pairs[-1].values())
        for name in ([names[-1],BASE] if family=='radial' else [names[-1]]):
            values=[recount(areas[(name,family,q)]) for q in (2,3,4)];uncertainty={}
            for k in ('stress_L2','displacement_L2'):
                u=2*max(abs(values[1][k]-values[0][k]),abs(values[2][k]-values[1][k]));uncertainty[k]=u
            converged=all(uncertainty[k]<=contract['quadrature_budget'][k] for k in uncertainty)
            quad[name]=dict(family=family,orders=values,uncertainty=uncertainty,converged=converged)
    primary=recount(areas[(BASE,'radial',4)]);point_checks=[]
    for name in (BASE,ABASE,R28,A48,G64):
        folder=OUT/'C3'/name;data=read(folder/'field_samples.json');report=read(folder/'independent_recount.json')
        assert report['all_field_quadratures_converged']
        r,t=np.meshgrid([1.07,1.22,1.43,1.68,1.82],[.17,.38,.77,1.11,1.39],indexing='ij')
        expected_points=np.c_[r.ravel()*np.cos(t.ravel()),r.ravel()*np.sin(t.ravel())]
        np.testing.assert_array_equal(data['points'],expected_points)
        stress=np.asarray(data['stress']);ref=np.asarray(data['expected_stress']);error=np.linalg.norm(stress-ref,axis=(1,2))/np.maximum(1.,np.linalg.norm(ref,axis=(1,2)))
        point_checks.append(dict(name=name,points=data['points'],maximum_relative_stress=float(error.max()),field_hash=digest(folder/'field_samples.json')))
    diagnostics={family:diagnose(areas[(names[-1],family,3)]) for family,names in FAMILIES.items()}
    review_path=SAMPLES/'curved_independent_review.json';review=read(review_path) if review_path.exists() else {}
    hashes={p['name']:p['field_hash'] for p in point_checks}
    area_hashes={family:digest(areas[(names[-1],family,3)]/'fields.json') for family,names in FAMILIES.items()}
    area_hashes['primary_q4']=primary['fields_hash']
    reviewed=review.get('field_hashes')==hashes and review.get('area_field_hashes')==area_hashes and review.get('unresolved_controlling_violation') is False and isinstance(review.get('rationale'),str) and bool(review['rationale'])
    evidence=dict(reference_conditions_verified=True,history_verified=True,geometry_coverage_verified=True,normal_pressure_verified=True,
        residual_normalization_verified=True,tolerance_profile='strict',physical_history=read(OUT/'C3'/BASE/'physical.json')+[read(OUT/'C3'/BASE/'report.json')['large_increment']['physical']],
        samples=dict(metric='area_weighted_discrete_L2',frozen=True,positive_weights_verified=True,area=3*np.pi/4,stress_floor=1.,displacement_floor=1e-12,quadrature_convergence_verified=all(v['converged'] for v in quad.values())),
        independent_point_audit=dict(completed=True,unresolved_controlling_violation=False if reviewed else None),refinement_studies=studies,
        relative_errors=dict(stress_L2=max(v['orders'][-1]['stress_L2']+v['uncertainty']['stress_L2'] for v in quad.values()),
            displacement_L2=max(v['orders'][-1]['displacement_L2']+v['uncertainty']['displacement_L2'] for v in quad.values()),
            plastic_radius=max(hist[n]['work']['front_relative'] for n in quad),
            dissipation=max(hist[n]['work']['work_relative'] for n in quad),refinement_response=max(differences)))
    assessment=assess_cylinder(evidence,policy)
    write(SAMPLES/'curved_factor_assessment.json',dict(status=assessment['status'],assessment=assessment,evidence=evidence,
        primary=primary,quadrature=quad,histories=hist,independent_points=point_checks,diagnostics=diagnostics,independent_review_area_bindings=area_hashes,
        factor_input_regression_hash=digest(OUT/'C3/factor_input_regression.json'),contract_hash=digest(SAMPLES/'curved_study_contract.json'),
        scope='Cylinder only. Other P8 benchmarks, full P8 gate, release and main merge remain separate.',release_authorized=False))
    print(assessment,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--require-complete',action='store_true');args=parser.parse_args();main(args.require_complete)
