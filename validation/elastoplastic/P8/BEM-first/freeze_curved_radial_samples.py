"""Freeze common composite area rules from input partitions, not field errors."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from cylinder_geometry_audit import OUT
from relocate_case3 import HERE,read,write,digest


def main():
    names=['nonlinear_a16_r20_band16_fixed_boundary','nonlinear_a16_r24_band20','nonlinear_a16_r28_band24_fixed_boundary']
    paths=[OUT/'C3'/name/'input.json' for name in names];models=[read(p) for p in paths]
    bounds=[s['curved_sector'] for m in models for s in m['regions'][0]['plastic_support']]
    radii=sorted({x for a,b,_,_ in bounds for x in (a,b)});angles=sorted({x for _,_,a,b in bounds for x in (a,b)})
    folder=HERE.parent.parent/'acceptance_v3/cylinder';folder.mkdir(parents=True,exist_ok=True)
    for order in (2,3):
        z,w=leggauss(order);points=[];weights=[]
        for a,b in zip(radii,radii[1:]):
            r=(a+b)/2+(b-a)*z/2;wr=w*(b-a)/2
            for lo,hi in zip(angles,angles[1:]):
                t=(lo+hi)/2+(hi-lo)*z/2;wt=w*(hi-lo)/2
                rr,tt=np.meshgrid(r,t,indexing='ij');points.extend(np.c_[rr.ravel()*np.cos(tt.ravel()),rr.ravel()*np.sin(tt.ravel())].tolist())
                weights.extend((wr[:,None]*wt[None,:]*rr).ravel().tolist())
        assert min(weights)>0 and np.isclose(sum(weights),3*np.pi/4,rtol=1e-13)
        data=dict(points=points,weights=weights,area=float(sum(weights)),stress_floor_kPa=1.,displacement_floor_m=1e-12,
            rule='Positive polar Gauss on union of all three predeclared radial partitions and their common angular partition.',
            order_per_interval=order,radial_intervals=len(radii)-1,angular_intervals=len(angles)-1,
            input_hashes={name:digest(path) for name,path in zip(names,paths)},
            scope='Supplemental common quadrature sensitivity for discontinuous P0 fields; global 12/24/36 and legacy25 are preserved.')
        path=folder/f'curved_radial_composite_q{order}.json'
        if path.exists():assert read(path)==data
        else:write(path,data)
        print(order,len(points),'frozen positive weights',flush=True)


if __name__=='__main__':main()
