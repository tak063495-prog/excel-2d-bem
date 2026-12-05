"""Resolve all candidate source intersections on one common symmetry boundary."""
from curved_cylinder_trial import model_for
from cylinder_geometry_audit import OUT
from relocate_case3 import read,write,digest


def main():
    names=['nonlinear_a16_r20_band16_fixed_boundary','nonlinear_a16_r24_band20','nonlinear_a16_r28_band24_fixed_boundary']
    paths=[OUT/'C3'/n/'input.json' for n in names]
    radii=sorted({x for p in paths for s in read(p)['regions'][0]['plastic_support'] for x in s['curved_sector'][:2]})
    model=model_for(16,24,.05,20,axis_radii=radii,axis_min_subdivisions=3)
    model['axis_union_design']=dict(radial_intervals=len(radii)-1,minimum_subdivisions=3,
        input_hashes={n:digest(p) for n,p in zip(names,paths)},
        source='Candidate input interfaces only; common boundary geometry, material and normal pressure.')
    path=OUT/'C3/frozen_union_axis3.json'
    if path.exists():assert read(path)==model
    else:write(path,model)
    print('Frozen union symmetry boundary',len(model['regions'][0]['elements'])*6,'unknowns',flush=True)


if __name__=='__main__':main()
