"""Partial-profile endpoint pressure must be checked on both cut faces."""
from pathlib import Path
import json,os,subprocess,sys
from types import SimpleNamespace
import numpy as np
import openpyxl
import pytest

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'tools/exssas'))
from run_contact import paired_pressures,dry_opening_violation


@pytest.mark.parametrize('patches',[False,True])
@pytest.mark.parametrize('reverse',[False,True])
def test_both_sides_and_tolerance(patches,reverse):
    point=np.array([[1.,.05],[1.,1.75]])
    regions=[dict(mesh=SimpleNamespace(x=point.copy()),patch_pressure=np.array(v)) for v in [[0,0],[14.5,0]]]
    pairs=[(0,0,1,0),(0,1,1,1)]
    if reverse:pairs=[(b,j,a,i) for a,i,b,j in pairs]
    problem=SimpleNamespace(regions=regions,pairs=pairs)
    pieces=[dict(owner=dict(pressure=v)) for v in [[0,0,0],[15,0,-10]]]
    values=paired_pressures(problem,pieces,patches)
    v=dry_opening_violation(problem,values)
    assert v['pair']==0 and max(v['pressure_a'],v['pressure_b'])==pytest.approx(14.5)
    assert v['point_a']==v['point_b']==[1.,.05]
    assert dry_opening_violation(problem,np.full((2,2),1e-9)) is None
    assert dry_opening_violation(problem,np.array([[0,1.0001e-9],[0,0]])) is not None


def workbook(path,profile):
    w=openpyxl.Workbook();w.remove(w.active)
    sheets={name:w.create_sheet(name) for name in ['POINT','LAYOR','SOIL','LOAD','INPUT','SETTING','CENTER']}
    points=[(0,0),(3,0),(3,2),(0,2),*profile]
    for row,(x,y) in enumerate(points,5):
        for col,value in zip('BCD',[row-4,x,y]):sheets['POINT'][f'{col}{row}']=value
    data=dict(POINT={'E3':len(points)},LAYOR={'F2':1,'D8':'4 3','D9':'5 6','D10':'1 2 3 4 1'},SOIL={'L2':1,'C6':'Synthetic','D6':'S','E6':18,'F6':20,'G6':30,'H6':100,'K6':'通過層'},LOAD={'G3':0},INPUT={'F16':1,'F10':1,'G39':1,'F48':3},SETTING={'F4':10,'F5':2,'F6':2,'F18':1,'F19':4},CENTER={'G4':1,'D14':1,'E14':1,'F14':.5,'D15':2,'E15':1,'F15':.5,'D19':1,'E19':2,'F19':.5,'F45':0})
    for sheet,cells in data.items():
        for cell,value in cells.items():sheets[sheet][cell]=value
    w.save(path);w.close()


@pytest.mark.parametrize('patches',[False,True])
@pytest.mark.parametrize('profile,wet',[
    ([(0,1.5),(1,1.5)],True),
    ([(1,1.5),(3,1.5)],True),
    ([(0,-1),(3,-1)],False),
])
def test_actual_cli_rejects_one_sided_pressure_and_allows_dry(tmp_path,patches,profile,wet):
    book=tmp_path/'synthetic.xlsx';workbook(book,profile);before=book.read_bytes()
    polygon=tmp_path/'moving.json';polygon.write_text(json.dumps([[0,0],[1,0],[1,2],[0,2]]))
    out=tmp_path/'out';cmd=[sys.executable,'-B',str(ROOT/'tools/exssas/run_contact.py'),str(book),'--out',str(out),'--moving-polygon',str(polygon),'--young','10000','--poisson','.3','--backend','dense','--spacing','.35','--arc-spacing','.25','--factors','1','--opening','--equilibrium-compatibility']
    if patches:cmd.append('--body-patches')
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1')
    run=subprocess.run(cmd,capture_output=True,text=True,encoding='utf8',env=env,timeout=180)
    assert book.read_bytes()==before
    if wet:
        assert run.returncode==2,(run.stdout,run.stderr)
        assert 'Pressurized opening is not qualified' in run.stderr
        v=json.loads((out/'opening_pressure_rejection.json').read_text())
        assert max(v['pressure_a'],v['pressure_b'])>1 and min(v['pressure_a'],v['pressure_b'])==0
        assert not (out/'result.json').exists()
    else:
        assert run.returncode==0,(run.stdout,run.stderr)
        r=json.loads((out/'result.json').read_text())
        assert r['trials'][0]['accepted'] and r['global_safety_factor'] is None
