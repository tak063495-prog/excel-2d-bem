"""Insert support-edge endpoints into 2D boundary meshes without changing BCs."""
import copy
import numpy as np
from .meshes import Mesh


def align_boundary(model):
    if model['dimension']!=2:return copy.deepcopy(model),False
    result=copy.deepcopy(model);points=np.array([v for r in result['regions'] for s in r.get('plastic_support',[]) for v in s['vertices']],float)
    maps=[];meshes=[];changed=False
    for region in result['regions']:
        mesh=Mesh(region['vertices'],region['elements'],2,region.get('element_order',result.get('element_order',2)),result.get('integration'))
        origin=mesh.vertices[0];scale=mesh.scale;near=1e-10*scale
        assigned={}
        for bc in region.get('boundary_conditions',[]):
            for e in bc['elements']:
                if e in assigned:raise ValueError('Duplicate boundary condition on an element.')
                assigned[e]=bc
        vertices=[];lookup={};elements=[];bcs=[];mapping={}
        def vertex(p):
            key=tuple(np.round((p-origin)/scale,12))
            if key not in lookup:lookup[key]=len(vertices);vertices.append(p.tolist())
            return lookup[key]
        for e,curve in enumerate(mesh.curves):
            a,b=curve[0],curve[-1];edge=b-a;length=np.linalg.norm(edge);cuts=[0.,1.]
            if len(points):
                if mesh.planar[e]:
                    t=(points-a)@edge/(length**2);projection=a+t[:,None]*edge
                    cuts.extend(t[(t>near/length)&(t<1-near/length)&(np.linalg.norm(points-projection,axis=1)<=near)].tolist())
                else:
                    for p in points:
                        st,distance=mesh.closest(e,p);t=(float(st[0])+1)/2
                        if distance<=near and near/length<t<1-near/length:cuts.append(t)
            cuts=sorted(cuts);unique=[cuts[0]]
            for t in cuts[1:]:
                if (t-unique[-1])*length>near:unique.append(t)
            mapping[e]=[];changed=changed or len(unique)>2
            for lo,hi in zip(unique,unique[1:]):
                geometry=np.array([lo,(lo+hi)/2,hi]) if mesh.order==2 else np.array([lo,hi])
                positions=mesh.geometry(e,(2*geometry-1)[:,None])[0]
                ids=[vertex(p) for p in positions];mapping[e].append(len(elements));elements.append(ids)
                if e in assigned:
                    old=assigned[e];values=np.asarray(old['values'],float)
                    if values.shape==(2,):new_values=values.tolist()
                    else:
                        parent_s=lo+hi-1+(hi-lo)*mesh.param_nodes[:,0]
                        new_values=(mesh.shape(parent_s[:,None])@values).tolist()
                    bcs.append(dict(elements=[len(elements)-1],type=list(old['type']),values=new_values))
        region.update(vertices=vertices,elements=elements,boundary_conditions=bcs)
        maps.append(mapping);meshes.append(Mesh(vertices,elements,2,mesh.order,result.get('integration')))
    if not changed:return copy.deepcopy(model),False
    for interface in result.get('interfaces',[]):
        names=[r['name'] for r in result['regions']];a=names.index(interface['region_a']);b=names.index(interface['region_b'])
        left=[];right=[];tol=1e-9*max(meshes[a].scale,meshes[b].scale)
        for e,f in zip(interface['elements_a'],interface['elements_b']):
            for child in maps[a][e]:
                curve=meshes[a].curves[child]
                candidates=[j for j in maps[b][f] if min(np.max(abs(curve-meshes[b].curves[j])),np.max(abs(curve-meshes[b].curves[j][::-1])))<=tol]
                if len(candidates)!=1:raise ValueError('Refined interface does not conform.')
                left.append(child);right.append(candidates[0])
        interface['elements_a']=left;interface['elements_b']=right
    return result,changed
