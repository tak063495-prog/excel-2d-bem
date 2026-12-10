"""Exact quadratic panel subdivision, preserving geometry and P0 sources."""
import argparse
import copy
import numpy as np
from cylinder_geometry_audit import OUT,group
from relocate_case3 import read,write,digest
from elasticbem.meshes import Mesh


def main(pieces):
    base=OUT/'C3/nonlinear_a16_r24_band20/input.json';model=copy.deepcopy(read(base));spec=model['regions'][0]
    old=Mesh(spec['vertices'],spec['elements'],2,2);vertices=[];elements=[];conditions=[];parents=[]
    for e,bc in enumerate(spec['boundary_conditions']):
        assert bc['elements']==[e]
        cuts=np.linspace(-1.,1.,pieces+1) if group(old,e) in ('inner','outer') else [-1.,1.]
        for lo,hi in zip(cuts,cuts[1:]):
            y=old.geometry(e,np.array([[lo],[(lo+hi)/2],[hi]]))[0];start=len(vertices)
            vertices.extend(y.tolist());elements.append([start,start+1,start+2]);parents.append(e)
            conditions.append(dict(elements=[len(elements)-1],type=bc['type'],values=[0.,0.]))
    mapping={};nodes=[];indices=[]
    for vertex in vertices:
        key=tuple(np.round(vertex,14))
        if key not in mapping:mapping[key]=len(nodes);nodes.append(vertex)
        indices.append(mapping[key])
    elements=[[indices[i] for i in e] for e in elements];mesh=Mesh(nodes,elements,2,2)
    for e,bc in enumerate(conditions):
        if group(mesh,e)=='inner':bc['values']=(-model['normal_pressure']*mesh.normal[e*3:(e+1)*3]).tolist()
    s,w=mesh.regular_rule(48)
    area=lambda m:sum(.5*float((w*m.geometry(e,s)[1])@np.sum(m.geometry(e,s)[0]*m.geometry(e,s)[2],axis=1)) for e in range(m.ne))
    np.testing.assert_allclose(area(mesh),area(old),rtol=1e-13,atol=1e-13)
    for e,parent in enumerate(parents):
        for point in mesh.geometry(e,np.array([[-1.],[-.3],[.4],[1.]]))[0]:
            assert old.closest(parent,point)[1]<1e-12*old.scale
    spec.update(vertices=nodes,elements=elements,boundary_conditions=conditions)
    model['arc_subdivision']=dict(pieces=pieces,original_input_hash=digest(base),geometry_preserved=True,source_support_unchanged=True,
        boundary_parent_elements=parents,area=area(mesh))
    path=OUT/f'C3/frozen_arc{pieces}.json'
    if path.exists():assert read(path)==model
    else:write(path,model)
    print(pieces,'panels per original arc',mesh.x.size,'boundary unknowns',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--pieces',type=int,choices=[2,4,8,12,16],required=True);args=parser.parse_args();main(args.pieces)
