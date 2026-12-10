"""Cut mouths and partial water endpoints must survive floating-point noding."""
from pathlib import Path
import sys
import numpy as np
from shapely.geometry import Polygon
from shapely.ops import unary_union
from elasticbem.model import BoundaryActions

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'tools/exssas'))
from exssas_ground import audit_geometry
from run_contact import contact_model


def test_almost_collinear_cut_mouth_and_discontinuous_profile_ends():
    g=dict(kh=0,gamma_water=10,ground=[[0,1.9],[3,3.4]],water=[[1,1],[2,1]],loads=[],
           layers=[dict(id=1,polygon=[[0,0],[3,0],[3,3.4],[0,1.9],[0,0]],cohesion=0,phi=30,gamma_t=18,gamma_sat=20)])
    g['audit']=audit_geometry(g)
    a,b=.123,.789;top=lambda x:1.9+.5*x
    wedge=[[a,top(a)+1e-15],[b,top(b)-.01],[b,top(b)+1e-15]]
    model,pieces=contact_model(g,None,young=10000,poisson=.3,spacing=.5,arc_spacing=.1,moving_polygon=wedge,body_patches=True)
    polys=[Polygon(p['vertices']) for p in pieces]
    assert abs(sum(p.area for p in polys)-unary_union(polys).area)<1e-9
    assert abs(unary_union(polys).area-g['audit']['area'])<1e-8
    assert sum(i['contact'] for i in model['interfaces'])==2
    action=BoundaryActions.from_model(model)
    assert action.pairs
    for r in action.regions:
        assert 'body_patches' in r
    # Neither side of the partial profile is extrapolated into x<1 or x>2.
    for r in action.regions:
        outside=(r['mesh'].x[:,0]<1-1e-8)|(r['mesh'].x[:,0]>2+1e-8)
        np.testing.assert_allclose(r['patch_pressure'][outside],0,atol=1e-9)
