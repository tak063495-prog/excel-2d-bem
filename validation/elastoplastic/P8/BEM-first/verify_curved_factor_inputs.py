"""Independently check factor separation and source-coordinate coverage."""
import copy
import numpy as np
from relocate_case3 import read,write,digest,HERE
from cylinder_geometry_audit import OUT,group
from curved_cylinder_trial import CurvedProblem
from mapped_curved_sources import load_sector,MappedCurvedSector
from curved_area_l2 import local_coordinates
from elasticbem.meshes import Mesh,geom_line


def host(model):
    spec=model['regions'][0]
    return Mesh(spec['vertices'],spec['elements'],2,2)


def main():
    root=OUT/'C3';frozen=root/'frozen_factors';manifest=read(frozen/'manifest.json');rows=[]
    baseline=read(root/'nonlinear_a16_r24_band20_fixed_boundary_arc4/input.json')
    original=baseline['regions'][0];parents=[load_sector(s) for s in original['plastic_support']]
    for count in (32,48):
        path=frozen/f'angular{count}.json';model=read(path);spec=model['regions'][0];pieces=count//16
        assert digest(path)==next(r['input_hash'] for r in manifest['rows'] if r['label']==f'angular{count}')
        left,right=copy.deepcopy(original),copy.deepcopy(spec);left.pop('plastic_support');right.pop('plastic_support')
        assert left==right,'Angular study changed the boundary or material.'
        cells=[load_sector(s) for s in spec['plastic_support']];assert len(cells)==len(parents)*pieces
        for i,parent in enumerate(parents):
            children=cells[pieces*i:pieces*(i+1)]
            np.testing.assert_allclose(sum(c.measure for c in children),parent.measure,rtol=1e-12,atol=1e-14)
            np.testing.assert_allclose(sum((c.measure*c.center for c in children)),parent.measure*parent.center,rtol=1e-12,atol=1e-14)
            cuts=np.linspace(-1.,1.,pieces+1)
            for c,lo,hi in zip(children,cuts,cuts[1:]):
                assert c.a==parent.a and c.b==parent.b
                expected=geom_line(np.array([[lo],[(lo+hi)/2],[hi]]),2)[0]@parent.direction_controls
                np.testing.assert_array_equal(c.direction_segments[0][2],expected)
        rows.append(dict(factor='angular',level=count,source_cells=len(cells),exact_geometry_and_moments=True,boundary_frozen=True))
    arc8=read(root/'nonlinear_a16_r24_band20_fixed_boundary_arc8/input.json')['regions'][0]
    assert arc8['plastic_support']==original['plastic_support']
    arc8_hashes={}
    for count in (32,48):
        path=frozen/f'angular{count}arc8.json';model=read(path);spec=model['regions'][0]
        a,b=copy.deepcopy(spec),copy.deepcopy(arc8);a.pop('plastic_support');b.pop('plastic_support');assert a==b
        assert spec['plastic_support']==read(frozen/f'angular{count}.json')['regions'][0]['plastic_support']
        assert digest(path)==next(r['input_hash'] for r in manifest['rows'] if r['label']==f'angular{count}arc8')
        arc8_hashes[path.name]=digest(path)
        rows.append(dict(factor='angular',level=count,boundary_arc_pieces=8,boundary_frozen=True,source_partition_identical_to_arc4=True))
    samples=HERE.parent.parent/'acceptance_v3/cylinder'
    write(samples/'curved_angular_arc8_samples_link.json',dict(status='IDENTICAL_SOURCE_PARTITIONS_VERIFIED',inputs=arc8_hashes,
        sample_hashes={p.name:digest(p) for p in samples.glob('curved_factor_angular_q*.json')},
        scope='Only the host boundary subdivision changes. Existing predeclared points and weights remain untouched; old arc4 failure retained.'))
    arc12=read(frozen/'angular16arc12.json')['regions'][0]
    assert arc12['plastic_support']==original['plastic_support']
    arc12_hashes={'angular16arc12.json':digest(frozen/'angular16arc12.json')}
    for count in (32,48):
        path=frozen/f'angular{count}arc12.json';model=read(path);spec=model['regions'][0]
        a,b=copy.deepcopy(spec),copy.deepcopy(arc12);a.pop('plastic_support');b.pop('plastic_support');assert a==b
        assert spec['plastic_support']==read(frozen/f'angular{count}.json')['regions'][0]['plastic_support']
        assert digest(path)==next(r['input_hash'] for r in manifest['rows'] if r['label']==f'angular{count}arc12')
        mesh=host(model);ends=mesh.curves[:,[0,-1]].reshape(-1,2)
        for cell in map(load_sector,spec['plastic_support']):
            if cell.a!=1.:continue
            for point in (cell.direction_segments[0][2][0],cell.direction_segments[-1][2][-1]):
                assert np.min(np.linalg.norm(ends-point,axis=1))<1e-12
                assert np.min(np.linalg.norm(ends-2*point,axis=1))<1e-12
        arc12_hashes[path.name]=digest(path)
        rows.append(dict(factor='angular',level=count,boundary_arc_pieces=12,boundary_frozen=True,
            source_partition_identical_to_arc4=True,source_ray_endpoints_are_boundary_element_endpoints=True))
    write(samples/'curved_angular_arc12_samples_link.json',dict(status='IDENTICAL_SOURCE_PARTITIONS_AND_CONFORMING_ENDPOINTS_VERIFIED',inputs=arc12_hashes,
        sample_hashes={p.name:digest(p) for p in samples.glob('curved_factor_angular_q*.json')},
        scope='All three angular levels share the identical arc12 host; original sample points and weights retained.'))
    gbase=read(root/'nonlinear_a16_r24_band20_fixed_boundary_arc16/input.json');bm=host(gbase)
    def axes(mesh):
        return [mesh.curves[e].tolist() for e in range(mesh.ne) if 'symmetry' in group(mesh,e)]
    for count in (32,64):
        path=frozen/f'geometry{count}.json';model=read(path);mesh=host(model);spec=model['regions'][0]
        assert digest(path)==next(r['input_hash'] for r in manifest['rows'] if r['label']==f'geometry{count}')
        assert mesh.ne==bm.ne
        np.testing.assert_allclose(axes(mesh),axes(bm),rtol=0.,atol=1e-14)
        axis_roundoff=float(np.max(abs(np.asarray(axes(mesh))-axes(bm))))
        assert spec['material']==original['material'] and model['normal_pressure']==baseline['normal_pressure']
        assert [s['curved_sector'] for s in spec['plastic_support']]==[s['curved_sector'] for s in original['plastic_support']]
        for cell in map(load_sector,spec['plastic_support']):
            assert len(cell.direction_segments)==count//16
            for lo,hi,g in cell.direction_segments:
                angles=np.array([lo,(lo+hi)/2,hi]);np.testing.assert_array_equal(g,np.c_[np.cos(angles),np.sin(angles)])
            y,w=cell.volume_rule(8);np.testing.assert_allclose(w.sum(),cell.measure,rtol=1e-12,atol=1e-14)
        s,w=mesh.regular_rule(64);area=0.;sag=0.
        for e in range(mesh.ne):
            y,j,n=mesh.geometry(e,s);kind=group(mesh,e);area+=.5*float((w*j)@np.sum(y*n,axis=1))
            if kind in ('inner','outer'):
                radius=1. if kind=='inner' else 2.;sag=max(sag,float(max(abs(np.linalg.norm(y,axis=1)-radius))))
        rows.append(dict(factor='geometry',level=count,source_partition_and_axis_boundary_frozen=True,
            panels=mesh.ne,maximum_axis_coordinate_roundoff=axis_roundoff,
            maximum_radial_geometry_error=sag,relative_area_error=abs(area-3*np.pi/4)/(3*np.pi/4)))
    # Exact inverse mapping on a restricted original curve, including internal
    # geometry joins which are not boundaries of a composite source cell.
    parent=parents[20];cuts=np.linspace(-1.,1.,5);segments=[]
    for a,b in zip(cuts,cuts[1:]):
        g=geom_line(np.array([[a],[(a+b)/2],[b]]),2)[0]@parent.direction_controls
        segments.append([float(np.arctan2(g[0,1],g[0,0])),float(np.arctan2(g[-1,1],g[-1,0])),g])
    cell=MappedCurvedSector(parent.a,parent.b,segments[0][0],segments[-1][1],segments)
    g=geom_line(np.linspace(-.9,.9,19)[:,None],2)[0]@parent.direction_controls
    rho=(parent.a+parent.b)/2;points=rho*g
    np.testing.assert_allclose(local_coordinates(points,cell),rho,rtol=0.,atol=1e-12)
    np.testing.assert_allclose(local_coordinates(points,parent),rho,rtol=0.,atol=1e-12)
    assert cell.contains(points).all()
    bad=read(frozen/'geometry32.json');supports=bad['regions'][0]['plastic_support'];source=supports[0]
    source['direction_segments'][0][2][1][0]*=.999999
    changed=load_sector(source);source['vertices']=changed.vertices[:4].tolist()
    fake=object.__new__(CurvedProblem);fake.model=bad
    try:fake._support_cells({},supports)
    except ValueError as exc:assert 'radial layers' in str(exc)
    else:raise AssertionError('Mismatched radial geometry was accepted.')
    bad=read(frozen/'geometry32.json');supports=bad['regions'][0]['plastic_support'];angle=supports[0]['curved_sector'][2:]
    for source in supports:
        if source['curved_sector'][2:]==angle:
            for part in source['direction_segments']:part[2]=(np.asarray(part[2])*1.000001).tolist()
            source['vertices']=load_sector(source).vertices[:4].tolist()
    fake=object.__new__(CurvedProblem);fake.model=bad
    try:fake._support_cells({},supports)
    except ValueError as exc:assert 'ray geometry' in str(exc)
    else:raise AssertionError('Disconnected angular source geometry was accepted.')
    write(root/'factor_input_regression.json',dict(status='PASS',rows=rows,inverse_and_internal_join_regression=True,
        malformed_radial_geometry_rejected=True,disconnected_angular_geometry_rejected=True,manifest_hash=digest(frozen/'manifest.json'),
        source_hash=digest(HERE/'verify_curved_factor_inputs.py'),scope='Factor input verification; nonlinear and field evidence is assessed separately.'))
    print('factor separation, geometry, inverse mapping and malformed input regression PASS',flush=True)


if __name__=='__main__':main()
