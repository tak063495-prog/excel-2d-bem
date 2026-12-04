"""Finite quarter-cylinder circular-punch fixture and separate volume mesh.

Top punch can be smooth or rough, with no contact/lift-off model. The outer
side and bottom are fixed, symmetry planes constrain their normal component.
The circular boundaries are faceted: angular and domain convergence are
required. Reference capacity factors are not assigned by this factory.
"""
from collections import defaultdict
import numpy as np


def circular_footing_fixture(angular=4,vertical=1,*,boundary_refinements=0,radius=1.,outer=8.,depth=4.,settlement=.001,rough=False,plastic=True,E=30000.,nu=.3,cohesion=10.):
    if not isinstance(angular,int) or isinstance(angular,bool) or angular<2 or not isinstance(vertical,int) or isinstance(vertical,bool) or vertical<1:
        raise ValueError('Angular>=2 and vertical>=1 required.')
    if not isinstance(boundary_refinements,int) or isinstance(boundary_refinements,bool) or not 0<=boundary_refinements<=2:raise ValueError('Boundary refinements integer 0..2 required.')
    if not isinstance(rough,bool) or not isinstance(plastic,bool):raise ValueError('Explicit boolean rough/plastic required.')
    if not np.isfinite([radius,outer,depth,settlement,E,nu,cohesion]).all() or not 0<radius<outer or min(depth,settlement,E,cohesion)<=0 or not -1<nu<.5:
        raise ValueError('Positive finite foundation geometry/load/material required.')
    angles=np.linspace(0,np.pi/2,angular+1);directions=np.c_[np.cos(angles),np.sin(angles)];directions[0]=[1.,0.];directions[-1]=[0.,1.]
    section=np.r_[[[0.,0.]],radius*directions,outer*directions];n=len(section);triangles=[]
    for i in range(angular):
        a=1+i;b=a+1;A=angular+2+i;B=A+1
        triangles.extend([[0,a,b],[a,A,B],[a,B,b]])
    nodes=np.array([[x,y,z] for z in np.linspace(-depth,0.,vertical+1) for x,y in section]);tets=[]
    for layer in range(vertical):
        for tri in triangles:
            a,b,c=sorted(tri);a+=layer*n;b+=layer*n;c+=layer*n;A=a+n;B=b+n;C=c+n
            tets.extend([[a,b,c,C],[a,b,B,C],[a,A,B,C]])
    faces=defaultdict(list)
    for ids in tets:
        for omitted in range(4):
            face=[ids[i] for i in range(4) if i!=omitted];a,b,c=nodes[face]
            if np.dot(np.cross(b-a,c-a),nodes[ids[omitted]]-a)>0:face[1],face[2]=face[2],face[1]
            faces[tuple(sorted(face))].append(face)
    if any(len(v)>2 for v in faces.values()):raise ValueError('Nonmanifold reference tetrahedra.')
    vertices=nodes.tolist();midpoints={};elements=[];conditions=[];punch=[]
    def midpoint(a,b):
        key=tuple(sorted([a,b]))
        if key not in midpoints:midpoints[key]=len(vertices);vertices.append(((np.array(vertices[a])+vertices[b])/2).tolist())
        return midpoints[key]
    tolerance=1e-12*max(outer,depth)
    for v in faces.values():
        if len(v)!=1:continue
        a,b,c=v[0];p=nodes[[a,b,c]];e=len(elements);elements.append([a,b,c,midpoint(a,b),midpoint(b,c),midpoint(c,a)])
        if np.max(abs(p[:,2]+depth))<tolerance:kind=['u']*3;values=[0.,0.,0.]
        elif np.max(abs(p[:,2]))<tolerance:
            if np.max(np.linalg.norm(p[:,:2],axis=1))<=radius+tolerance:
                kind=['u','u','u'] if rough else ['t','t','u'];values=[0.,0.,-settlement];punch.append(e)
            else:kind=['t']*3;values=[0.,0.,0.]
        elif np.max(abs(p[:,0]))<tolerance:kind=['u','t','t'];values=[0.,0.,0.]
        elif np.max(abs(p[:,1]))<tolerance:kind=['t','u','t'];values=[0.,0.,0.]
        else:kind=['u']*3;values=[0.,0.,0.]
        conditions.append(dict(elements=[e],type=kind,values=values))
    for _ in range(boundary_refinements):
        refined=[];bcs=[];new_punch=[];old_punch=set(punch)
        for old,(face,bc) in enumerate(zip(elements,conditions)):
            a,b,c,ab,bc_mid,ca=face
            for x,y,z in [[a,ab,ca],[ab,b,bc_mid],[ca,bc_mid,c],[ab,bc_mid,ca]]:
                e=len(refined);refined.append([x,y,z,midpoint(x,y),midpoint(y,z),midpoint(z,x)])
                bcs.append(dict(elements=[e],type=bc['type'],values=bc['values']))
                if old in old_punch:new_punch.append(e)
        elements,conditions,punch=refined,bcs,new_punch
    material=dict(E=E,nu=nu,gamma=0.);spec=dict(name='circular_foundation',vertices=vertices,elements=elements,element_order=2,material=material,boundary_conditions=conditions)
    if plastic:
        material.update(model='mohr_coulomb',c=cohesion,phi_deg=0.,psi_deg=0.)
        spec['plastic_support']=[dict(vertices=nodes[ids].tolist(),id=f'tet:{i}') for i,ids in enumerate(tets)]
    model=dict(dimension=3,state='three_dimensional',regions=[spec],solver=dict(backend='dense'),nonlinear=dict(method='reduced_lu',max_unknowns=10000),load_steps=[.1,.25,.5,.75,1.],integration=dict(boundary_order=12,self_order=48))
    reference=dict(nodes=nodes.tolist(),tetrahedra=tets,angular=angular,vertical=vertical,radius=radius,outer=outer,depth=depth,settlement=settlement,rough=rough,punch_elements=punch,
                   scope='Separate tetrahedral reference mesh; not used for production BEM integration or unknowns.')
    return model,reference
