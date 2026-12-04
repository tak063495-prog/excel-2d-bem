"""P6 subdivision/containment against known measures and independent coverage."""
import hashlib,json,platform,subprocess,sys,time,traceback
from pathlib import Path
from datetime import datetime,timezone
from itertools import product
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.adaptive_geometry import refine_cell,triangulate_polygon,validate_polygon_partition,boundary_polygon
from elasticbem.plastic_support import SupportCell
from elasticbem.gravity import measure
from elasticbem import Mesh
from generate_examples import box_mesh

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P6/geometry'

def subdivision(vertices,expected,axis=None,offset=0.):
    cell=SupportCell(np.array(vertices,float)+offset);children=refine_cell(cell,axis)
    assert abs(sum(measure(c.mesh) for c in children)-expected)<1e-9*expected
    assert min(np.linalg.norm(c.center-cell.center) for c in children)<1e-9*cell.scale
    rng=np.random.default_rng(142)
    if cell.dimension==2:
        # Dense random membership, independently of polygon clipping.
        p=cell.vertices.min(axis=0)+rng.random((2000,2))*np.ptp(cell.vertices,axis=0)
    else:p=cell.vertices.min(axis=0)+rng.random((2000,3))*np.ptp(cell.vertices,axis=0)
    def inside(c,points):return np.all((points-c.vertices[0])@c.equations[:,:c.dimension].T+c.equations[:,c.dimension]<0,axis=1)
    mask=inside(cell,p);counts=sum(inside(c,p).astype(int) for c in children)
    assert np.all(counts[mask]==1) and np.all(counts[~mask]==0)
    return dict(children=len(children),measure=sum(c.measure for c in children),random_points=len(p),central_point_retained=True)

def polygons():
    slope=np.array([[0,0],[20,0],[20,4],[16,4],[10,10],[0,10]],float)
    rows=[]
    for shift in [0.,1e6]:
        polygon=slope+shift;cells=[SupportCell(t) for t in triangulate_polygon(polygon)]
        row=validate_polygon_partition(polygon,cells);assert abs(row['area']-158.)<1e-10;rows.append(row)
    host=[[0,0],[2,0],[2,1],[1,1],[1,2],[0,2]]
    crossing=SupportCell([[.5,.5],[1.5,.5],[1.5,1],[.5,1.5]])
    try:validate_polygon_partition(host,[crossing])
    except ValueError as e:assert 'crosses' in str(e)
    else:raise AssertionError('Vertex-inside but edge-outside support accepted.')
    for bad in [[],[[0,0],[1,0]],[[0,0],[0,1],[1,0]],[[0,0],[2,2],[0,2],[2,0],[3,-1]]]:
        try:triangulate_polygon(bad)
        except ValueError:pass
        else:raise AssertionError('Invalid polygon accepted.')
    v,e,_=box_mesh(2,n=4);mesh=Mesh(v,e,2,2);assert len(boundary_polygon(mesh))==4
    return dict(slope_partitions=rows,notch_crossing_rejected=True,invalid_polygons_rejected=True,collinear_boundary_removed=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);cases=[]
    def check(name,fn):
        start=time.perf_counter()
        try:r=dict(test=name,status='PASS',detail=fn())
        except Exception:r=dict(test=name,status='FAIL',traceback=traceback.format_exc())
        r['seconds']=time.perf_counter()-start;cases.append(r);print(json.dumps(r),flush=True)
    with threadpool_limits(1):
        tri=[[0,0],[1,0],[0,1]];quad=[[0,0],[1,0],[1,1],[0,1]];tet=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]];cube=list(product((0,1),repeat=3))
        for name,v,volume,axis in [('tri',tri,.5,None),('quad',quad,1.,None),('quad strip',quad,1.,1),('tet',tet,1/6,None),('hex',cube,1.,None),('hex strip',cube,1.,0)]:
            check(name,lambda v=v,q=volume,a=axis:subdivision(v,q,a))
        skew=np.array(cube)@np.array([[1.,.2,.1],[0.,1.,.3],[0.,0.,1.]])
        check('skew hex',lambda:subdivision(skew,1.))
        check('translated quad',lambda:subdivision(quad,1.,None,1e6))
        check('nonconvex polygons and input guards',polygons)
    report=dict(phase='P6 geometry',status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases,
                verified_at=datetime.now(timezone.utc).isoformat(),source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')},environment=dict(python=sys.version,platform=platform.platform()))
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');return int(report['status']!='PASS')

if __name__=='__main__':raise SystemExit(main())
