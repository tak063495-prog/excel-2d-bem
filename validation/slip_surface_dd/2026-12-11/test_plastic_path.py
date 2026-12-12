import json
from pathlib import Path
import sys
from types import SimpleNamespace
import pytest

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'tools/exssas'))
from run_plastic import advance_path,interval_estimate,continuum_model,plastic_partition
from elasticbem.elastoplastic import NonlinearError,coupled_model_signature
from excel_runner import summary
from build_excel import saved_trial
from exssas_ground import audit_geometry


class Problem:
    def trial(self,target,parent):
        if target-parent.factor>.25000001:raise NonlinearError('NONLINEAR_LIMIT','Numerical increment limit')
        return SimpleNamespace(factor=target,parent=parent)
    def commit(self,parent,trial):
        assert parent is trial.parent
        return SimpleNamespace(factor=trial.factor)


def test_load_recovery_preserves_parent_and_reaches_full_load():
    parent=SimpleNamespace(factor=0.);accepted=[];rejected=[]
    final=advance_path(Problem(),parent,[1.,2.],on_accept=lambda s,t:accepted.append(s.factor),
                       on_reject=lambda t,e,s:rejected.append((s.factor,t)))
    assert parent.factor==0 and final.factor==2 and accepted==[.25,.5,.75,1,1.25,1.5,1.75,2]
    assert rejected[0]==(0,1)


def test_exhausted_recovery_is_unresolved_and_does_not_commit():
    class Unresolved(Problem):
        def trial(self,target,parent):raise NonlinearError('LINE_SEARCH_UNRESOLVED','unresolved')
    parent=SimpleNamespace(factor=0.)
    with pytest.raises(RuntimeError,match='unresolved'):
        advance_path(Unresolved(),parent,[1],on_accept=lambda s,t:pytest.fail('committed failed state'),on_reject=lambda *args:None,min_step=.1)
    assert parent.factor==0


def test_interval_never_claims_a_rigorous_lower_bound():
    g=dict(kh=0,gamma_water=10,ground=[[0,1],[4,3]],water=[[0,-1],[4,-1]],loads=[],
           layers=[dict(id=1,polygon=[[0,0],[4,0],[4,3],[0,1]],cohesion=0,phi=30,gamma_t=18,gamma_sat=20)])
    interval=interval_estimate(g,1.15,.005)
    assert interval['width']==pytest.approx(.0047005383792515)
    assert not interval['qualified'] and 1.15<interval['estimate']<interval['analytical_surface_upper']
    assert interval_estimate(g,1,.005) is None
    with pytest.raises(ValueError,match='exceeds'):interval_estimate(g,1.2,.005)
    g['layers'][0]['cohesion']=1
    with pytest.raises(ValueError,match='eligible'):interval_estimate(g,1,.005)


def test_interval_roundoff_keeps_actual_trial_and_orders_excel_endpoints(monkeypatch):
    monkeypatch.setattr('run_plastic.free_face_bounds', lambda _: [{'static_fs_upper_limit': 1.15}])
    for factor in (1.15 - .5e-10, 1.15, 1.15 + .5e-10):
        interval = interval_estimate({},factor,.005)
        row = summary({'safety_factor_interval':interval})
        assert interval['accepted_trial_factor'] == factor
        assert row['passing'] == min(factor, 1.15)
        assert row['passing'] <= row['estimate'] <= row['upper']
        assert row['width'] == row['upper'] - row['passing']
        assert row['bound_roundoff_adjusted'] == (factor > 1.15)
    with pytest.raises(ValueError,match='exceeds'):
        interval_estimate({},1.15 + 2e-10,.005)


def test_saved_trial_uses_its_own_settings_and_marks_legacy_mesh_limits_unknown(tmp_path):
    g=dict(kh=0,gamma_water=10,ground=[[0,1],[4,3]],water=[[0,-1],[4,-1]],loads=[],
           source={'sha256':'a'*64},
           layers=[dict(id=1,polygon=[[0,0],[4,0],[4,3],[0,1],[0,0]],cohesion=0,phi=30,gamma_t=18,gamma_sat=20)])
    g['audit']=audit_geometry(g)
    options=dict(young=5000,poisson=.2,spacing=2.5,cell_area=.8,max_unknowns=7000,
                 cohesionless_area=.5,surface_band=dict(layers=[1],depth=.15,area=.05),
                 memory_mb=3072,flow='direct',surface_spacing=None)
    factor=1.15
    model=continuum_model(g,factor=factor,**options)
    model['load_steps']=list(map(float,model['load_steps']))
    result=dict(status='CONVERGED_SRM_ESTIMATE',last_accepted_factor=2,source_sha256='a'*64,
                strength_factor=factor,flow_model='direct',run_settings=options,
                accepted_state={'factors':[1.,2.],'signature':coupled_model_signature(model)})
    (tmp_path/'model.json').write_text(json.dumps(model))
    path=tmp_path/'result.json'
    path.write_text(json.dumps(result))
    saved,cells=saved_trial(tmp_path,g)
    assert saved['status']=='CONVERGED_SRM_ESTIMATE'
    assert [cells[f'C{i}'] for i in range(8,16)]==[5000,.2,1.15,2.5,.8,.5,7000,.05]
    assert cells['D13']==1 and cells['D15']==.15
    assert '3072 MB' in cells['C29'] and '0.15 m' in cells['C29']
    options['spacing']=1.5
    path.write_text(json.dumps(result))
    with pytest.raises(ValueError,match='do not reproduce'):
        saved_trial(tmp_path,g)
    del result['run_settings']
    path.write_text(json.dumps(result))
    _,legacy=saved_trial(tmp_path,g)
    assert [legacy[f'C{i}'] for i in range(8,16)]==[5000,.2,1.15,None,None,None,7000,None]
    model['regions'][0]['material']['E']=10000
    (tmp_path/'model.json').write_text(json.dumps(model))
    with pytest.raises(ValueError,match='accepted full-load state'):
        saved_trial(tmp_path,g)


def test_plastic_partition_preserves_holes_and_the_surface_band_material():
    from shapely.geometry import Polygon
    from shapely.ops import unary_union
    from exssas_ground import audit_geometry
    polygon=Polygon([[0,0],[4,0],[4,3],[0,3]],holes=[[[1,1],[2,1],[2,2],[1,2]]])
    triangles=plastic_partition(polygon,.5)
    assert unary_union([Polygon(v) for v in triangles]).symmetric_difference(polygon).area<1e-12
    g=dict(kh=0,gamma_water=10,ground=[[0,1],[4,3]],water=[[0,-1],[4,-1]],loads=[],
           layers=[dict(id=1,polygon=[[0,0],[4,0],[4,3],[0,1],[0,0]],cohesion=0,phi=30,gamma_t=18,gamma_sat=20)])
    g['audit']=audit_geometry(g)
    plain=continuum_model(g,spacing=2,cell_area=1)
    refined=continuum_model(g,spacing=2,cell_area=1,surface_band=dict(layers=[1],depth=.1,area=.01))
    assert len(refined['regions'])==len(plain['regions'])==1
    a,b=plain['regions'][0],refined['regions'][0]
    assert a['material']==b['material'] and a['body_patches']==b['body_patches']
    assert len(b['plastic_support'])>len(a['plastic_support'])
    merged=unary_union([Polygon(v['vertices']) for v in b['plastic_support']])
    assert merged.symmetric_difference(Polygon(g['layers'][0]['polygon'])).area<1e-12
    equivalent=continuum_model(g,spacing=2,cell_area=1,flow='davis')['regions'][0]['material']
    import math
    assert equivalent['phi_deg']==pytest.approx(math.degrees(math.atan(.5)))
    assert equivalent['psi_deg']==equivalent['phi_deg'] and not equivalent['zero_psi_tension_apex']
    assert g['layers'][0]['phi']==30
    estimate=interval_estimate(g,.999,.005,flow='davis')
    assert estimate['analytical_surface_upper']==pytest.approx(1)
    assert 'Davis equivalent' in estimate['flow_model'] and not estimate['qualified']
    panels=continuum_model(g,spacing=2,cell_area=1,surface_spacing=.2)
    assert panels['regions'][0]['plastic_support']==plain['regions'][0]['plastic_support']
    assert len(panels['regions'][0]['elements'])>len(plain['regions'][0]['elements'])
    with pytest.raises(MemoryError,match='point budget'):continuum_model(g,surface_spacing=1e-8)
