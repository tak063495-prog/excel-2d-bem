"""Independent high-precision weak-kernel reference for constant 2D sources."""
import numpy as np


def displacement(points,cell,P,mat,atol=1e-14,max_points=300000):
    import mpmath
    points=np.asarray(points,float)
    if mat.dimension!=2 or P.degree!=0 or points.ndim!=2 or points.shape[1]!=2:raise ValueError('Constant 2D plastic source reference required.')
    potential=P.effective(mat).coefficients[(0,0)][:2,:2];previous=None;consecutive=0;count=0
    for precision in [35,45,55]:
        ctx=mpmath.mp.clone();ctx.dps=precision;M=ctx.mpf
        vertices=[[M(float(v)) for v in row] for row in cell.vertices]
        sigma=[[M(float(v)) for v in row] for row in potential]
        mu=M(mat.mu);nu=M(mat.effective_nu);reference=M(mat.log_reference);kappa=3-4*nu;answer=[]
        for point in points:
            target=[M(float(v)) for v in point];total=[M(0),M(0)]
            for a,b in zip(vertices,vertices[1:]+vertices[:1]):
                edge=[b[i]-a[i] for i in range(2)];length=ctx.sqrt(sum(v*v for v in edge));normal=[edge[1]/length,-edge[0]/length]
                traction=[sum(sigma[i][j]*normal[j] for j in range(2)) for i in range(2)]
                center=sum((target[i]-a[i])*edge[i] for i in range(2))/(length*length);center=max(M(0),min(M(1),center))
                bounds=sorted(set([M(0),center,M(1)]))
                for component in range(2):
                    def integrand(s):
                        nonlocal count
                        count+=1
                        if count>max_points:raise RuntimeError('High-precision plastic-reference point budget exceeded.')
                        r=[a[i]-target[i]+s*edge[i] for i in range(2)];radius2=sum(v*v for v in r)
                        if radius2==0:return M(0) # integrable endpoint, measure zero
                        logarithm=ctx.log(ctx.sqrt(radius2)/reference)
                        value=sum((-kappa*(1 if component==j else 0)*logarithm+r[component]*r[j]/radius2)*traction[j] for j in range(2))
                        return length*value/(8*ctx.pi*mu*(1-nu))
                    total[component]+=ctx.quadts(integrand,bounds,maxdegree=8)
            answer.append(total)
        if previous is not None:
            change=max(ctx.sqrt(sum((a-b)**2 for a,b in zip(x,y))) for x,y in zip(answer,previous))
            consecutive=consecutive+1 if change<atol else 0
            if consecutive>=2:return np.array([[float(v) for v in row] for row in answer]),dict(method='independent mp tanh-sinh weak Kelvin kernel',decimal_digits=precision,evaluations=count,last_change_m=float(change))
        previous=answer
    raise RuntimeError('High-precision plastic-source reference did not settle.')
