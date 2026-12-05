"""Area-weighted independent yield diagnostics and support connectivity for v2."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from localization_diagnostics import HERE,OUT,read,write
from elasticbem.constitutive_mc import MCParameters
from elasticbem.plastic_support import SupportCell


def adjacent(a,b):
    for p,q in zip(a,np.roll(a,-1,axis=0)):
        v=q-p;length=np.linalg.norm(v)
        for r,s in zip(b,np.roll(b,-1,axis=0)):
            cross=lambda x:float(v[0]*x[1]-v[1]*x[0])
            if abs(cross(r-p))>1e-9*length or abs(cross(s-p))>1e-9*length:continue
            interval=sorted([float((r-p)@v/length),float((s-p)@v/length)])
            if min(length,interval[1])-max(0.,interval[0])>1e-9:return True
    return False


def main():
    root=HERE/'r_adaptivity';frozen=read(root/'holdout.json');n=frozen['existing_independent'];sl=slice(50,50+n)
    base=read(HERE/'refinement/Case3-corrected-L5/input.json')
    areas=np.repeat([SupportCell(s['vertices']).measure/8 for s in base['regions'][0]['plastic_support']],8)
    results={}
    for label in ('R0','R1','R2','R3'):
        folder=HERE/'refinement/Case3-corrected-L5' if label=='R0' else root/label
        model=read(folder/'input.json');supports=[np.array(s['vertices']) for s in model['regions'][0]['plastic_support']]
        audit=root/label/'holdout';frames=read(audit/'frames.json');meta=read(audit/'report.json')
        owners=np.array(meta['owner_cells'])[sl];m=model['regions'][0]['material'];yield_max=np.zeros(n);frame_stats=[]
        consistency=np.max([f['relative_errors'][sl] for f in frames],axis=0)
        for f in frames:
            F=f['strength_factor'];p=MCParameters(m['E'],m['nu'],m['c']/F,float(np.rad2deg(np.arctan(np.tan(np.deg2rad(m['phi_deg']))/F))),0.)
            stress=np.array(f['stress'])[sl];principal=np.linalg.eigvalsh(stress)[:,::-1]
            excess=np.maximum(0.,np.max(principal@p.yield_normals.T-p.intercept,axis=1))
            normalized=excess/np.maximum(max(1.,p.c),np.linalg.norm(stress,axis=(1,2)))
            yield_max=np.maximum(yield_max,normalized)
            frame_stats.append(dict(gravity=f['gravity_load_factor'],F=F,
                yield_area_fraction=float(sum(areas[normalized>.01])/sum(areas)),maximum_yield_excess=float(max(normalized))))
        violating=yield_max>.01;active=sorted(set(owners[violating].tolist()));edges=[]
        for i,a in enumerate(active):
            for j in range(i+1,len(active)):
                b=active[j]
                if adjacent(supports[a],supports[b]):edges.extend([(i,j),(j,i)])
        if active:
            rr,cc=zip(*edges) if edges else ([],[])
            graph=csr_matrix((np.ones(len(rr)),(rr,cc)),shape=(len(active),len(active)))
            count,labels=connected_components(graph,directed=False)
        else:count=0;labels=np.array([],int)
        components=[]
        for k in range(count):
            ids=[active[i] for i in np.flatnonzero(labels==k)];xyz=np.vstack([supports[i] for i in ids])
            mask=violating&np.isin(owners,ids)
            components.append(dict(supports=ids,bounds=[xyz.min(axis=0).tolist(),xyz.max(axis=0).tolist()],
                estimated_violating_area=float(sum(areas[mask])),maximum_yield_excess=float(max(yield_max[mask]))))
        results[label]=dict(independent_points=n,total_area=float(sum(areas)),yield_threshold=.01,
            yield_area_fraction=float(sum(areas[violating])/sum(areas)),consistency_area_fraction=float(sum(areas[consistency>.01])/sum(areas)),
            maximum_yield_excess=float(max(yield_max)),yield_weighted_rms=float(np.sqrt(np.average(yield_max**2,weights=areas))),
            consistency_weighted_rms=float(np.sqrt(np.average(consistency**2,weights=areas))),components=components,frames=frame_stats,
            aggregation='Union over all accepted gravity frames at each fixed independent point.',
            unresolved_mechanism_controlling_violation=None,
            area_weighting='Eight fixed independent Halton samples per original support; original support area / 8.',
            scope='Finite stratified area estimate and geometric connectivity. Fs and mechanism dominance remain unconfirmed.')
    write(OUT/'L1/v2_spatial_footprint.json',dict(schema_version=2,Case3=results))


if __name__=='__main__':main()
