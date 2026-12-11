from pathlib import Path
import copy,json,sys
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'tools/exssas'))
from run_srm import baseline_inputs


def test_restart_requires_same_case_and_a_complete_full_load_history(tmp_path):
    model={'regions':[{'material':{'E':10000.,'nu':.3,'c':1.,'phi_deg':20.},'vertices':[[0.,0.],[1.,0.],[0.,1.]],'body_patches':[{'pressure':[0.,0.,0.]}]}],
           'nonlinear':{'tolerance':1e-12},'load_steps':[.1,1.,2.]}
    record={'status':'CONVERGED_CONTINUUM_ESTIMATE','source_sha256':'a'*64,'strength_factor':.97,'accepted_state':{'factors':[0.,.1,1.,2.]}}
    def write(m=model,r=record):
        (tmp_path/'model.json').write_text(json.dumps(m));(tmp_path/'result.json').write_text(json.dumps(r))
    write();expected=copy.deepcopy(model);expected['regions'][0]['material']['E']=10000
    expected['regions'][0]['body_patches'][0]['pressure']=(0.,0.,0.)
    m,r=baseline_inputs(tmp_path,expected,'a'*64,.97)
    assert isinstance(m['regions'][0]['material']['E'],float) and r==record
    for change in ['pressure','geometry','tolerance']:
        wrong=copy.deepcopy(expected)
        if change=='pressure':wrong['regions'][0]['body_patches'][0]['pressure']=[10.,0.,0.]
        if change=='geometry':wrong['regions'][0]['vertices'][1][0]=2
        if change=='tolerance':wrong['nonlinear']['tolerance']=1e-5
        with pytest.raises(ValueError,match='model does not match'):baseline_inputs(tmp_path,wrong,'a'*64,.97)
    with pytest.raises(ValueError,match='source or strength'):baseline_inputs(tmp_path,expected,'b'*64,.97)
    with pytest.raises(ValueError,match='source or strength'):baseline_inputs(tmp_path,expected,'a'*64,.98)
    partial=copy.deepcopy(record);partial['accepted_state']['factors'][-1]=1.9;write(r=partial)
    with pytest.raises(ValueError,match='full gravity'):baseline_inputs(tmp_path,expected,'a'*64,.97)
    unresolved=copy.deepcopy(record);unresolved['status']='UNRESOLVED_CONTINUUM_TRIAL';write(r=unresolved)
    with pytest.raises(ValueError,match='completed baseline'):baseline_inputs(tmp_path,expected,'a'*64,.97)
