"""P8 explicit support-aligned straight boundary refinement.

Use coarse factory inputs: existing element endpoints are retained. BCs must
be constant per edge. This changes discretization only; it does not alter the
support partition, material parameters or prescribed physical data.
"""
import copy
import numpy as np
from .adaptive_boundary import align_boundary
from .benchmarks import polygon_boundary
from .meshes import Mesh


def support_aligned_boundary(model,max_length,grading=3.):
    if model.get('dimension')!=2 or len(model.get('regions',[]))!=1 or model.get('interfaces'):
        raise ValueError('Benchmark boundary refinement requires one 2D region without interfaces.')
    result=copy.deepcopy(model);r=result['regions'][0]
    mesh=Mesh(r['vertices'],r['elements'],2,r.get('element_order',result.get('element_order',2)),result.get('integration'))
    if not all(mesh.planar):raise ValueError('Benchmark refinement requires straight boundary segments.')
    for bc in r['boundary_conditions']:
        if np.asarray(bc['values']).shape!=(2,):raise ValueError('Benchmark refinement requires constant per-edge BC values.')
    result,_=align_boundary(result);r=result['regions'][0];assigned={}
    for bc in r['boundary_conditions']:
        for e in bc['elements']:
            if e in assigned:raise ValueError('Duplicate boundary BC assignment.')
            assigned[e]=dict(type=bc['type'],values=bc['values'])
    edges=r['elements'];following={int(e[0]):(i,int(e[-1])) for i,e in enumerate(edges)}
    index=int(edges[0][0]);polygon=[];bcs=[];seen=set()
    for _ in edges:
        if index in seen:raise ValueError('Boundary is not one closed loop.')
        seen.add(index);e,next_index=following[index]
        if e not in assigned:raise ValueError('Benchmark refinement requires an explicit BC on every edge.')
        polygon.append(r['vertices'][index]);bcs.append(assigned[e]);index=next_index
    if index!=edges[0][0]:raise ValueError('Boundary is not closed.')
    v,e,bc=polygon_boundary(polygon,bcs,max_length,grading)
    r.update(vertices=v,elements=e,boundary_conditions=bc,element_order=2)
    return result
