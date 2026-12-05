"""P8 explicit composite-slope variant; no published reference Fs is assumed."""
import copy
import numpy as np
from .benchmarks import polygon_boundary,polygon_grid_supports
from .benchmark_boundary import support_aligned_boundary
from .adaptive_boundary import align_boundary


def mixed_slope_model(manifest,boundary_h=1.,support_h=4.,grading=3.):
    expected=[[0,0],[20,0],[20,4],[16,4],[10,10],[0,10]]
    if manifest.get('kind')!='benchmark_manifest_not_solver_input' or not np.array_equal(manifest['vertices'],expected):
        raise ValueError('The fixed Case1-4 slope geometry is required for this explicit variant.')
    polygons=[[[0,0],[10,0],[10,10],[0,10]],[[10,0],[20,0],[20,4],[16,4],[10,10]]]
    bcs=[[['u','u'],['t','t'],['t','t'],['u','t']],[['u','u'],['u','t'],['t','t'],['t','t'],['t','t']]]
    regions=[]
    for k,(polygon,kinds) in enumerate(zip(polygons,bcs)):
        name='left_MC' if k==0 else 'right_MC';v,e,bc=polygon_boundary(polygon,[dict(type=t,values=[0.,0.]) for t in kinds],1e6)
        material=copy.deepcopy(manifest['material']);material.update(c=20. if k==0 else 10.,phi_deg=5. if k==0 else 25.)
        if k==1:material['E']*=2
        supports=polygon_grid_supports(polygon,support_h)
        for s in supports:s['id']=name+':'+s['id']
        regions.append(dict(name=name,vertices=v,elements=e,element_order=2,material=material,boundary_conditions=bc,plastic_support=supports))
    model=dict(dimension=2,state=manifest['state'],gravity_direction=manifest['gravity_direction'],regions=regions,
               solver=dict(backend='dense'),nonlinear=dict(method='reduced_lu',max_unknowns=10000),load_steps=[.1,.25,.5,.75,1.],integration=dict(boundary_order=32,self_order=96))
    # All support vertices from both materials must appear on both interface
    # sides before grading. The left interface is the canonical discretization.
    model,_=align_boundary(model)
    for k in range(2):
        one=copy.deepcopy(model);one['regions']=[one['regions'][k]]
        model['regions'][k]=support_aligned_boundary(one,boundary_h,grading)['regions'][0]
    left,right=model['regions'];curves=np.array(left['vertices'])[np.array(left['elements'])]
    iface=np.flatnonzero(np.max(abs(curves[:,:,0]-10.),axis=1)<1e-10).tolist()
    iface.sort(key=lambda e:float(curves[e,:,1].mean()))
    right_curves=np.array(right['vertices'])[np.array(right['elements'])]
    old_iface=set(np.flatnonzero(np.max(abs(right_curves[:,:,0]-10.),axis=1)<1e-10).tolist())
    bc_by_element={e:bc for bc in right['boundary_conditions'] for e in bc['elements']}
    elements=[];conditions=[]
    for e,ids in enumerate(right['elements']):
        if e in old_iface:continue
        conditions.append(dict(elements=[len(elements)],type=bc_by_element[e]['type'],values=bc_by_element[e]['values']));elements.append(ids)
    vertices=right['vertices'];lookup={tuple(np.round(p,11)):i for i,p in enumerate(vertices)}
    def vertex(p):
        key=tuple(np.round(p,11))
        if key not in lookup:lookup[key]=len(vertices);vertices.append(p.tolist())
        else:vertices[lookup[key]]=p.tolist()
        return lookup[key]
    paired={}
    for e in reversed(iface):
        paired[e]=len(elements);elements.append([vertex(p) for p in curves[e][::-1]])
    right.update(vertices=vertices,elements=elements,boundary_conditions=conditions)
    left['boundary_conditions']=[bc for bc in left['boundary_conditions'] if bc['elements'][0] not in iface]
    model['interfaces']=[dict(region_a=left['name'],region_b=right['name'],elements_a=iface,elements_b=[paired[e] for e in iface])]
    return model
