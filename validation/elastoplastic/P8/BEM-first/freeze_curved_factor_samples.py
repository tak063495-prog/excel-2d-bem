"""Predeclare positive composite rules from source interfaces, without fields."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from relocate_case3 import read,write,digest,HERE
from cylinder_geometry_audit import OUT


DEST=HERE.parent.parent/'acceptance_v3/cylinder'


def unique(values):
    result=[]
    for v in sorted(set(values)):
        if not result or v-result[-1]>1e-12:result.append(v)
    return result


def main():
    base=OUT/'C3'
    families=dict(radial=[base/f'nonlinear_a16_r{r}_band{n}_fixed_boundary_arc4/input.json' for r,n in ((20,16),(24,20),(28,24))],
        angular=[base/'nonlinear_a16_r24_band20_fixed_boundary_arc4/input.json']+[base/f'frozen_factors/angular{n}.json' for n in (32,48)],
        geometry=[base/'nonlinear_a16_r24_band20_fixed_boundary_arc16/input.json']+[base/f'frozen_factors/geometry{n}.json' for n in (32,64)])
    rows=[]
    for family,paths in families.items():
        cells=[s['curved_sector'] for p in paths for s in read(p)['regions'][0]['plastic_support']]
        radii=unique([r for a,b,_,_ in cells for r in (a,b)]);angles=unique([t for _,_,lo,hi in cells for t in (lo,hi)])
        for order in (2,3,4):
            z,w=leggauss(order);points=[];weights=[]
            for a,b in zip(radii,radii[1:]):
                r=(a+b)/2+(b-a)*z/2;wr=w*(b-a)/2
                for lo,hi in zip(angles,angles[1:]):
                    t=(lo+hi)/2+(hi-lo)*z/2;wt=w*(hi-lo)/2;rr,tt=np.meshgrid(r,t,indexing='ij')
                    points.extend(np.c_[rr.ravel()*np.cos(tt.ravel()),rr.ravel()*np.sin(tt.ravel())].tolist())
                    weights.extend((wr[:,None]*wt[None,:]*rr).ravel().tolist())
            assert min(weights)>0 and np.isclose(sum(weights),3*np.pi/4,rtol=1e-13)
            path=DEST/f'curved_factor_{family}_q{order}.json'
            data=dict(points=points,weights=weights,area=float(sum(weights)),stress_floor_kPa=1.,displacement_floor_m=1e-12,
                rule='Positive polar composite Gauss on the union of predeclared source interfaces; coincident floating endpoints coalesced at 1e-12.',
                family=family,order_per_interval=order,radial_intervals=len(radii)-1,angular_intervals=len(angles)-1,
                inputs={str(p.relative_to(HERE)):digest(p) for p in paths},
                scope='Frozen from geometry before any new factor-study field audit. No error-driven point removal or projection.')
            if path.exists():assert read(path)==data
            else:write(path,data)
            rows.append(dict(family=family,order=order,points=len(points),sample_hash=digest(path)))
    write(DEST/'curved_factor_samples_manifest.json',dict(status='FROZEN',rows=rows))
    print(rows,flush=True)


if __name__=='__main__':main()
