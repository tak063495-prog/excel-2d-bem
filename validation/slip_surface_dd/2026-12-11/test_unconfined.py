import numpy as np
import pytest
from elasticbem.unconfined import unconfined

def test_steady_squared_head_and_flux_sign():
    r=unconfined(10.,40,1e-4,.2,[dict(time_s=0,left_m=4,right_m=3)])
    h=np.asarray(r['steps'][0]['head_m']); x=np.asarray(r['x_m'])
    np.testing.assert_allclose(h*h,16+(9-16)*x/10,atol=1e-12)
    np.testing.assert_allclose(r['steps'][0]['face_discharge_m2_s'],3.5e-5,rtol=2e-3)
    assert r['steps'][0]['balance_error_m2']<1e-14

def test_transient_recharge_conserves_storage():
    r=unconfined(10.,20,1e-5,.25,[dict(time_s=0,left_m=3,right_m=3),dict(time_s=100,left_m=3,right_m=3,recharge_m_s=1e-6)])
    s=r['steps'][-1]; assert np.all(np.asarray(s['head_m'])>0); assert s['balance_error_m2']<1e-11
    assert s['face_discharge_m2_s'][0] < 0 and s['face_discharge_m2_s'][-1] > 0

def test_changed_heads_and_validation():
    r=unconfined(4.,8,1e-4,.2,[dict(time_s=0,left_m=3,right_m=3),dict(time_s=10,left_m=4)])
    assert r['steps'][-1]['head_m'][0]>r['steps'][0]['head_m'][0]
    with pytest.raises(ValueError): unconfined(4.,8,1e-4,.2,[dict(time_s=1,left_m=3,right_m=3)])
    with pytest.raises(ValueError): unconfined(4.,8,1e-4,.2,[dict(time_s=0,left_m=3,right_m=3),dict(time_s=0,left_m=3)])
    with pytest.raises(ValueError): unconfined(4.,8,1e-4,.2,[dict(time_s=0,left_m=3,right_m=3)],initial=[1,2])

def test_drawdown_refinement_and_global_balance():
    import json
    def mean(n):
        model = unconfined(10., n, .001, .2,
                           [dict(time_s=0, left_m=4, right_m=4),
                            dict(time_s=100, left_m=2, right_m=3)])
        json.dumps(model, allow_nan=False)
        s = model["steps"][-1]
        q = s["face_discharge_m2_s"]
        drop = 4.-np.mean(s["head_m"])
        assert 0 < drop < 2
        assert .2*10*drop == pytest.approx(100*(q[-1]-q[0]), abs=1e-8)
        return drop
    a, b, c = map(mean, [10, 20, 40])
    assert abs(c-b) < abs(b-a)
