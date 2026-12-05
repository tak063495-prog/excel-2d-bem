"""Freeze independent angular and geometry studies before solving virgin paths."""
import argparse
import copy
import numpy as np
from relocate_case3 import read,write,digest
from cylinder_geometry_audit import OUT,group
from curved_cylinder_trial import model_for,run
from mapped_curved_sources import MappedCurvedSector,load_sector
from elasticbem.meshes import Mesh,geom_line


DEST=OUT/'C3/frozen_factors'
LABELS=('angular32','angular48','geometry32','geometry64','angular32arc8','angular48arc8','angular32arc12','angular48arc12')


def sector(a,b,segments):
    lo,hi=segments[0][0],segments[-1][1]
    cell=MappedCurvedSector(a,b,lo,hi,segments)
    return dict(vertices=cell.vertices[:4].tolist(),curved_sector=[a,b,lo,hi],direction_segments=segments)


def angular_model(count,boundary_arc=4):
    model=copy.deepcopy(read(OUT/f'C3/nonlinear_a16_r24_band20_fixed_boundary_arc{boundary_arc}/input.json'))
    base=model['regions'][0];supports=[];pieces=count//16
    assert count in (32,48)
    for spec in base['plastic_support']:
        parent=load_sector(spec);cuts=np.linspace(-1.,1.,pieces+1)
        for left,right in zip(cuts,cuts[1:]):
            g=geom_line(np.array([[left],[(left+right)/2],[right]]),2)[0]@parent.direction_controls
            lo=float(np.arctan2(g[0,1],g[0,0]));hi=float(np.arctan2(g[2,1],g[2,0]))
            supports.append(sector(parent.a,parent.b,[[lo,hi,g.tolist()]]))
    base['plastic_support']=supports;model['curved_cell_scheme']=2
    model['nonlinear']['max_unknowns']=8000
    model['factor_study']=dict(factor='angular',level=count,geometry_angular=16,boundary_arc_pieces=boundary_arc,
        exact_restriction=True,scope='Only source angular partition changes; radial grid, quadratic domain and boundary are fixed.')
    return model


def geometry_model(count):
    model=copy.deepcopy(read(OUT/'C3/nonlinear_a16_r24_band20_fixed_boundary_arc16/input.json'))
    base=model['regions'][0];original=copy.deepcopy(base);generated=model_for(count,24,.05,20)['regions'][0]
    mesh=Mesh(generated['vertices'],generated['elements'],2,2);vertices=[];elements=[];conditions=[]
    # Keep 256 quadratic panels on each arc at every geometry level.
    for e,bc in enumerate(generated['boundary_conditions']):
        cuts=np.linspace(-1.,1.,256//count+1) if group(mesh,e) in ('inner','outer') else [-1.,1.]
        for lo,hi in zip(cuts,cuts[1:]):
            points=mesh.geometry(e,np.array([[lo],[(lo+hi)/2],[hi]]))[0];start=len(vertices)
            vertices.extend(points.tolist());elements.append([start,start+1,start+2])
            conditions.append(dict(elements=[len(elements)-1],type=bc['type'],values=[0.,0.]))
    unique={};nodes=[];indices=[]
    for v in vertices:
        key=tuple(np.round(v,14))
        if key not in unique:unique[key]=len(nodes);nodes.append(v)
        indices.append(unique[key])
    elements=[[indices[i] for i in row] for row in elements];host=Mesh(nodes,elements,2,2)
    for e,bc in enumerate(conditions):
        if group(host,e)=='inner':bc['values']=(-model['normal_pressure']*host.normal[3*e:3*(e+1)]).tolist()
    supports=[]
    for spec in original['plastic_support']:
        a,b,lo,hi=spec['curved_sector'];angles=np.linspace(lo,hi,count//16+1);segments=[]
        for left,right in zip(angles,angles[1:]):
            theta=np.array([left,(left+right)/2,right]);g=np.c_[np.cos(theta),np.sin(theta)]
            segments.append([float(left),float(right),g.tolist()])
        supports.append(sector(a,b,segments))
    base.update(vertices=nodes,elements=elements,boundary_conditions=conditions,plastic_support=supports)
    assert len(original['elements'])==len(elements)
    model['curved_cell_scheme']=2;model['nonlinear']['max_unknowns']=8000
    model['factor_study']=dict(factor='geometry',level=count,source_angular=16,radial_rings=24,
        total_panels_per_arc=256,scope='Only quadratic geometry changes; source partition count, radial grid and boundary panel count are fixed.')
    return model


def prepare():
    DEST.mkdir(parents=True,exist_ok=True);rows=[]
    for label in LABELS:
        model=angular_model(int(label[7:].split('arc')[0]),int(label.split('arc')[1]) if 'arc' in label else 4) if label.startswith('angular') else geometry_model(int(label[8:]))
        cells=[load_sector(s) for s in model['regions'][0]['plastic_support']]
        mesh=Mesh(model['regions'][0]['vertices'],model['regions'][0]['elements'],2,2);s,w=mesh.regular_rule(48)
        area=sum(.5*float((w*mesh.geometry(e,s)[1])@np.sum(mesh.geometry(e,s)[0]*mesh.geometry(e,s)[2],axis=1)) for e in range(mesh.ne))
        np.testing.assert_allclose(sum(c.measure for c in cells),area,rtol=1e-12,atol=1e-12)
        path=DEST/(label+'.json')
        if path.exists():assert read(path)==model
        else:write(path,model)
        rows.append(dict(label=label,input_hash=digest(path),source_cells=len(cells),boundary_unknowns=mesh.x.size,
            total_unknowns=mesh.x.size+4*len(cells),area=area,area_error=abs(area-3*np.pi/4)/(3*np.pi/4)))
    write(DEST/'manifest.json',dict(status='FROZEN_BEFORE_TRIALS',rows=rows,
        baseline_angular='nonlinear_a16_r24_band20_fixed_boundary_arc4',
        baseline_angular_arc8='nonlinear_a16_r24_band20_fixed_boundary_arc8',
        baseline_angular_arc12='nonlinear_a16_r24_band20_fixed_boundary_arc12',
        baseline_geometry='nonlinear_a16_r24_band20_fixed_boundary_arc16',
        physical_tolerances_unchanged=True,resource_limit_unknowns=8000))
    print(rows,flush=True)


def execute(label):
    frozen=read(DEST/'manifest.json');entry=next(r for r in frozen['rows'] if r['label']==label);path=DEST/(label+'.json')
    assert digest(path)==entry['input_hash']
    angular=int(label[7:].split('arc')[0]) if label.startswith('angular') else 16
    tag='factor_'+label
    folder=OUT/f'C3/nonlinear_a{angular}_r24_band20_{tag}'
    if folder.exists():raise FileExistsError(folder)
    run(angular,24,large_step=True,inner_rings=20,actual_batch=True,pressure_batch=True,tag=tag,model_override=read(path))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    parser=argparse.ArgumentParser();parser.add_argument('--prepare',action='store_true');parser.add_argument('--run',choices=LABELS);args=parser.parse_args()
    with threadpool_limits(1):
        if args.prepare:prepare()
        if args.run:execute(args.run)
