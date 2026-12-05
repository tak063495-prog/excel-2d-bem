"""Reject unsupported curved routes before allocating solver matrices."""
import copy
from curved_cylinder_trial import CurvedProblem,model_for
from cylinder_geometry_audit import OUT
from relocate_case3 import write


def main():
    base=model_for(4,2,.1);rows=[]
    for name,change in [('fmm',dict(solver=dict(backend='fmm'))),('plane_stress',dict(state='plane_stress')),('3d',dict(dimension=3))]:
        model=copy.deepcopy(base);model.update(change)
        try:CurvedProblem(model)
        except ValueError as exc:
            assert 'requires' in str(exc);rows.append(dict(route=name,rejected=True,error=str(exc)))
        else:raise AssertionError('Unimplemented curved route accepted.')
    try:CurvedProblem(base,actual_batch=1)
    except ValueError:rows.append(dict(route='non_boolean_batch',rejected=True))
    else:raise AssertionError('Nonboolean batch flag accepted.')
    try:CurvedProblem(base,pressure_batch=1)
    except ValueError:rows.append(dict(route='non_boolean_pressure_batch',rejected=True))
    else:raise AssertionError('Nonboolean pressure batch flag accepted.')
    write(OUT/'C3/capability_regression.json',dict(status='PASS',rows=rows))


if __name__=='__main__':main()
