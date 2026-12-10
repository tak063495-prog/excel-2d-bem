"""Opt-in 2D dense BEM compatibility equations using exact force/moment balance.

The three left-null combinations of the double-layer matrix are replaced by
integrated equilibrium, retaining all other collocation combinations. This is
a separate discretization; raw collocation defects are reported and must be
checked under refinement. The ordinary collocation backend is unchanged.
"""
import numpy as np


def balance_operator(region):
    mesh, mat, op = region['mesh'], region['mat'], region['op']
    if mesh.dimension != 2 or not hasattr(op,'Hmatrix'):
        raise ValueError('Equilibrium compatibility currently requires a dense 2D operator.')
    z,w=mesh.regular_rule(8); basis=mesh.shape(z)
    functionals=np.zeros((3,2*len(mesh.x)))
    area=mx=my=0.
    origin=mesh.x.mean(axis=0)
    for e in range(mesh.ne):
        x,j,n=mesh.geometry(e,z)
        local=x-origin
        for k in range(mesh.nfield):
            index=2*(e*mesh.nfield+k)
            weight=w*j*basis[:,k]
            functionals[0,index]=weight.sum()
            functionals[1,index+1]=weight.sum()
            functionals[2,index]=-(weight*local[:,1]).sum()
            functionals[2,index+1]=(weight*local[:,0]).sum()
        area+=(w*j*local[:,0]*n[:,0]).sum()
        mx+=(w*j*.5*local[:,0]**2*n[:,0]).sum()
        my+=(w*j*.5*local[:,1]**2*n[:,1]).sum()
    if area<=0:raise ValueError('Positive oriented region area required.')
    body=mat.body_force
    body_resultant=np.array([area*body[0],area*body[1],mx*body[1]-my*body[0]])
    if 'body_patches' in region:
        from .body_patches import resultant
        body_resultant=resultant(region,origin)
    scale=np.array([mat.E,mat.E,mat.E*mesh.scale])
    rigid=np.zeros((2*len(mesh.x),3))
    rigid[0::2,0]=1;rigid[1::2,1]=1
    rigid[0::2,2]=-(mesh.x[:,1]-origin[1])/mesh.scale
    rigid[1::2,2]=(mesh.x[:,0]-origin[0])/mesh.scale
    rigid,_=np.linalg.qr(rigid)
    corrected_h=op.Hmatrix-(op.Hmatrix@rigid)@rigid.T
    u,s,_=np.linalg.svd(corrected_h,full_matrices=False)
    if s[-3]>1e-8*max(s[0],1e-30) or s[-4]<1e-12*max(s[0],1e-30):
        raise ValueError(f"Expected exactly three rigid-body compatibility modes in {region['name']}: {s[-4:]}, max={s[0]}")
    q=u[:,-3:]
    raw_h,raw_g=op.Hmatrix.copy(),op.Gmatrix.copy()
    op.Hmatrix=corrected_h-q@(q.T@corrected_h)
    op.Gmatrix=raw_g-q@(q.T@raw_g)-q@(functionals/scale[:,None])
    for i in range(len(mesh.x)):
        op.diagH[i]=op.Hmatrix[2*i:2*i+2,2*i:2*i+2]
        op.diagG[i]=op.Gmatrix[2*i:2*i+2,2*i:2*i+2]
    region['equilibrium']=dict(q=q,scale=scale,body=body_resultant,rawH=raw_h,rawG=raw_g,
                               raw_gravity=None,origin=origin,functionals=functionals)


def balance_rhs(region,value):
    info=region.get('equilibrium')
    if info is None:return value
    raw=np.asarray(value).ravel()
    info['raw_gravity']=raw.copy()
    q=info['q']
    return (raw-q@(q.T@raw)-q@(info['body']/info['scale'])).reshape(value.shape)


def raw_defects(regions,displacement,traction):
    result=[]
    for r,u,t in zip(regions,displacement,traction):
        info=r.get('equilibrium')
        if info is None:continue
        residual=info['rawH']@u.ravel()-info['rawG']@t.ravel()-info['raw_gravity']
        scale=max(np.linalg.norm(info['raw_gravity']),np.linalg.norm(info['rawH']@u.ravel()),
                  np.linalg.norm(info['rawG']@t.ravel()),1e-14)
        force=info['functionals']@t.ravel()+info['body']
        result.append(dict(region=r['name'],raw_collocation_relative=float(np.linalg.norm(residual)/scale),
                           equilibrium_force_moment=force.tolist()))
    return result
