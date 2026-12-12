"""Synthetic typed inputs; no third-party workbook or VBA is redistributed."""
from pathlib import Path
from types import SimpleNamespace
import sys

import pytest
from shapely.geometry import Polygon
from shapely.ops import unary_union

for parent in Path(__file__).resolve().parents:
    found=next((p for p in [parent/'tools',parent/'tools/exssas'] if (p/'exssas_ground.py').exists()),None)
    if found:
        sys.path.insert(0,str(found));break
from exssas_ground import free_face_bounds,mesh_ground,partition,pore_pressure,read_ground,write_json


def test_one_material_boundary_does_not_require_multiline_geometry():
    from exssas_ground import audit_geometry
    g=dict(kh=0,gamma_water=10,ground=[[0,2],[4,2]],water=[[0,-1],[4,-1]],loads=[],
           layers=[dict(id=1,polygon=[[0,0],[4,0],[4,2],[0,2],[0,0]],cohesion=100,phi=30,gamma_t=18,gamma_sat=20)])
    g['audit']=audit_geometry(g)
    for water_conforming in [True,False]:
        mesh=mesh_ground(g,1,split_water=water_conforming)
        assert mesh['area']==pytest.approx(8)
        assert set(mesh['attributes'])=={1}


def test_refinement_budget_rejects_an_incomplete_mesh():
    from exssas_ground import audit_geometry
    g=dict(kh=0,gamma_water=10,ground=[[0,2],[4,2]],water=[[0,-1],[4,-1]],loads=[],
           layers=[dict(id=1,polygon=[[0,0],[4,0],[4,2],[0,2],[0,0]],cohesion=100,phi=30,gamma_t=18,gamma_sat=20)])
    g['audit']=audit_geometry(g)
    # This request needs thousands of elements. Stop inside the native
    # mesher, then reject instead of silently accepting its coarse output.
    with pytest.raises(ValueError,match='Steiner point limit reached|requested local maximum area'):
        mesh_ground(g,.0001,split_water=False,max_steiner=10)
    for bad in [True,0,-1,1.5,100001]:
        with pytest.raises(ValueError,match='Steiner point limit'):
            mesh_ground(g,1,max_steiner=bad)
    for bad in [True,-1,31,float('nan')]:
        with pytest.raises(ValueError,match='minimum angle'):
            mesh_ground(g,1,quality_angle=bad)


class Sheet:
    def __init__(self,data):self.data=data
    def __getitem__(self,key):return SimpleNamespace(value=self.data.get(key))


class Book:
    def __init__(self,data):self.data=data;self.closed=False
    def __getitem__(self,key):return Sheet(self.data[key])
    def close(self):self.closed=True


@pytest.fixture
def source(tmp_path,monkeypatch):
    points=[(0,0),(4,0),(4,1),(4,2),(2,2),(2,1),(0,1),(1,.5),(3,1.5)]
    data=dict(POINT={'E3':'=COUNTIF(B5:B124,">=0")'},
              LAYOR={'F2':'=COUNTA(D10:D29)','D8':'7 6 5 4','D9':'8 9','D10':'1 2 3 6 7 1','D11':'6 3 4 5 6'},
              SOIL={'L2':'=MAX(COUNTIF(E6:E25,">=0"),COUNTA(C6:C25))'},
              LOAD={'G3':'=COUNTIF(E5:E14,">0")','C5':2,'D5':4,'E5':10,'F5':3},
              INPUT={'F16':1,'F10':1,'G39':1,'F48':3,'H18':.25},
              SETTING={'F4':10,'F5':2,'F6':2,'F18':1,'F19':4},
              CENTER={'G4':1,'D14':1,'E14':2,'F14':.5,'D15':3,'E15':2,'F15':.5,
                      'D19':10,'E19':18,'F19':.5,'F45':0})
    for row,(x,y) in enumerate(points,5):data['POINT'].update({f'B{row}':row-4,f'C{row}':x,f'D{row}':y})
    for row,values in enumerate([['lower','L',18,20,30,0,None,None,'通過層'],['upper','U',19,21,0,20,None,None,'通過層']],6):
        data['SOIL'].update({f'{col}{row}':value for col,value in zip('CDEFGHIJK',values)})
    book=Book(data)
    monkeypatch.setattr('exssas_ground.openpyxl.load_workbook',lambda *a,**kw:book)
    path=tmp_path/'untrusted.xlsm';path.write_bytes(b'Only literal synthetic inputs are used by the typed reader test.')
    return path,book,data


def test_counts_are_recomputed_and_source_not_saved(source):
    path,book,data=source
    before=path.read_bytes();g=read_ground(path)
    assert book.closed and path.read_bytes()==before
    assert len(g['points'])==9 and len(g['layers'])==2
    assert g['audit']['area']==pytest.approx(6)
    assert g['gamma_water']==10 and g['kh']==0 and g['loads'][0]['active']
    assert g['mechanics'] is None and g['physical_supports'] is None
    assert g['ground'][1][0]==g['ground'][2][0]  # vertical face retained


@pytest.mark.parametrize('sheet,cell,value',[
    ('SOIL','E6','=1+2'),('SOIL','G6',90),('SOIL','H6',-1),('SOIL','I6',.1),('SOIL','I6',False),('SOIL','F6',17),
    ('POINT','B6',1),('POINT','C5',float('nan')),('SETTING','F4',True),
    ('POINT','E3','=HYPERLINK("https://example.invalid")'),('CENTER','F45',6),
    ('LAYOR','D10','1 2 3 6 7'),('LAYOR','D9','9 8')])
def test_unsupported_or_malformed_inputs_rejected(source,sheet,cell,value):
    path,book,data=source;data[sheet][cell]=value
    with pytest.raises(ValueError):read_ground(path)
    assert book.closed


def test_water_is_bounded_and_total_weights_are_preserved(source):
    path,_,_=source;g=read_ground(path)
    assert pore_pressure(g,.9,0)==0
    assert pore_pressure(g,1,0)==pytest.approx(5)
    assert pore_pressure(g,2,.5)==pytest.approx(5)
    assert pore_pressure(g,3,0)==0  # original VBA uses a half-open last segment
    parts=partition(g)
    polygons=[Polygon(p['polygon']) for p in parts]
    assert sum(p.area for p in polygons)==pytest.approx(6)
    assert unary_union(polygons).area==pytest.approx(6)
    for p in parts:
        s=g['layers'][p['layer']-1]
        assert p['gamma']==s['gamma_sat' if p['wet'] else 'gamma_t']
        pt=Polygon(p['polygon']).representative_point();c,px,py=p['pressure']
        assert c+px*pt.x+py*pt.y==pytest.approx(pore_pressure(g,pt.x,pt.y),abs=1e-9)


def test_surface_wetting_is_interval_exact_and_collinear_profile_invariant():
    layer = dict(id=1, polygon=[[0, 0], [4, 0], [4, 3], [0, 1], [0, 0]],
                 cohesion=0, phi=30, gamma_t=18, gamma_sat=20)

    def ground(water):
        g = dict(kh=0, gamma_water=10, ground=[[0, 1], [4, 3]],
                 water=water, loads=[], layers=[layer])
        g['audit'] = {'bounds': [0, 0, 4, 3], 'area': 8, 'layers': 1}
        return g

    dry = ground([[.4, 0], [1.2, .2]])
    assert len(free_face_bounds(dry)) == 1
    wet = ground([[.4, 1], [1.2, 1.8]])
    assert free_face_bounds(wet) == []
    # Splitting the same affine water line must not change the screening result.
    split = ground([[.4, 1], [1.1, 1.7], [1.2, 1.8]])
    assert free_face_bounds(split) == []
    # Conservatively exclude a profile approaching the surface from the left.
    touch = ground([[.4, 0], [1.2, 1.6]])
    assert free_face_bounds(touch) == []
    assert free_face_bounds(ground([[.4, 1.2], [1.2, 1.6]])) == []
    assert free_face_bounds(ground([[.4, 0], [.400000001, 1.3]])) == []
    assert len(free_face_bounds(ground([[4., 5.], [5., 5.]]))) == 1
    # A positive-width wet interval immediately before the profile endpoint is wet.
    endpoint = ground([[.4, 0], [1.2, 2.0]])
    assert free_face_bounds(endpoint) == []


def test_mesh_keeps_material_boundaries_and_area(source):
    path,_,_=source;g=read_ground(path)
    for water in (False,True):
        mesh=mesh_ground(g,.4,split_water=water)
        assert mesh['area']==pytest.approx(6)
        assert len(mesh['triangles'])>2
        for tri,attr in zip(mesh['triangles'],mesh['attributes']):
            material=g['layers'][mesh['parts'][attr-1]['layer']-1]
            assert Polygon([mesh['vertices'][n] for n in tri]).difference(Polygon(material['polygon']).buffer(1e-8)).area<1e-8


def test_output_is_not_overwritten(tmp_path):
    path=tmp_path/'report.json';write_json(path,{'verified':True})
    with pytest.raises(FileExistsError):write_json(path,{'verified':False})


def test_free_face_bound_distinguishes_associated_and_davis():
    from exssas_ground import free_face_bounds
    import math
    g=dict(kh=0,ground=[[0,0],[2,1]],water=[[0,-1],[2,-1]],loads=[],
           layers=[dict(id=1,polygon=[[0,-2],[2,-2],[2,1],[0,0],[0,-2]],cohesion=0,phi=30,gamma_t=18)])
    b=free_face_bounds(g)[0]
    assert b['associated_fs_upper_limit']==pytest.approx(2/math.sqrt(3))
    assert b['davis_zero_psi_fs_upper_limit']==pytest.approx(1)
    g['layers'][0]['cohesion']=.1
    assert free_face_bounds(g)==[]
