"""Explicit unsupported-route rejection before building benchmark matrices."""
from multiplier_trial import MultiplierProblem,manufactured_model
from oversampled_trial import OversampledProblem
from curved_cylinder_trial import CurvedProblem,model_for
from relocate_case3 import HERE,write


def main():
    rows=[]
    for constructor,args in [(MultiplierProblem,()),(OversampledProblem,(2,))]:
        for state,dimension in [('plane_stress',2),('plane_strain',3)]:
            model=manufactured_model();model.update(state=state,dimension=dimension)
            try:constructor(model,*args)
            except ValueError as exc:
                assert 'prototype requires' in str(exc)
                rows.append(dict(prototype=constructor.__name__,state=state,dimension=dimension,rejected=True))
            else:raise AssertionError('Unsupported dimension/state accepted.')
    model=model_for(4,2,.1);model['solver']['backend']='fmm'
    try:CurvedProblem(model)
    except ValueError as exc:
        assert 'requires Dense' in str(exc)
        rows.append(dict(prototype='CurvedProblem',backend='fmm',rejected=True))
    else:raise AssertionError('Unimplemented FMM route accepted.')
    write(HERE/'localization_multiplier/unsupported_input_regression.json',dict(status='PASS',rows=rows))


if __name__=='__main__':main()
