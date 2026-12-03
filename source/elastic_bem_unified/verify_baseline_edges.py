"""P0: all checked-in examples, translation invariance, and invalid inputs."""
import copy
import json
from pathlib import Path
import traceback

import numpy as np
from threadpoolctl import threadpool_limits, threadpool_info
from elasticbem import solve_model, fields, Material
from generate_examples import block_model, two_material_model


def main():
    cases = []

    def check(name, function):
        try:
            detail = function()
            cases.append(dict(name=name, status='PASS', detail=detail))
        except Exception:
            cases.append(dict(name=name, status='FAIL', traceback=traceback.format_exc()))
        print(name, cases[-1]['status'], flush=True)

    def example(path):
        model = json.loads(path.read_text(encoding='utf-8'))
        model['solver']['backend'] = 'dense'
        regions, u, t, report = solve_model(model)
        assert report['converged'], report
        assert all(np.isfinite(v).all() for v in u+t)
        assert report['interface_displacement_jump_max'] == 0
        assert report['interface_traction_imbalance_max'] == 0
        return dict(dof=sum(a.size for a in u), residual=report['true_relative_residual'])

    def translation(d, state, order, joined=False, backend='dense'):
        make = two_material_model if joined else block_model
        base = make(d, state, n=(16 if backend=='fmm' else 2) if d==2 else 1, order=order)
        base['solver'] = dict(backend=backend,leaf=8,p=6 if d==2 else 4)
        # Binary-exact shift and vertex coordinates isolate algorithmic cancellation.
        shift = np.arange(1, d+1)*1e6
        moved = copy.deepcopy(base)
        for r in moved['regions']:
            r['vertices'] = (np.asarray(r['vertices'])+shift).tolist()
            r['interior_points'] = [(np.full(d, .5)+shift).tolist()] if not joined else []
        rb, ub, tb, pb = solve_model(base)
        rm, um, tm, pm = solve_model(moved)
        assert pb['converged'] and pm['converged']
        if backend=='fmm': assert len(rm[0]['op'].far)>0
        for r,spec in zip(rm,moved['regions']):
            np.testing.assert_array_equal(r['mesh'].vertices,spec['vertices'])
        for a,b in zip(ub,um): np.testing.assert_allclose(a,b,rtol=1e-8,atol=1e-10)
        for a,b in zip(tb,tm): np.testing.assert_allclose(a,b,rtol=1e-8,atol=1e-5)
        if not joined:
            vb,sb,prb = fields([np.full(d,.5)],rb[0]['mesh'],rb[0]['mat'],ub[0],tb[0])
            vm,sm,prm = fields([np.full(d,.5)+shift],rm[0]['mesh'],rm[0]['mat'],um[0],tm[0])
            assert prb[0]['converged'] and prm[0]['converged']
            assert prm[0]['point'] == (np.full(d,.5)+shift).tolist()
            np.testing.assert_allclose(vm,vb,rtol=1e-8,atol=1e-10)
            np.testing.assert_allclose(sm,sb,rtol=1e-8,atol=1e-5)
        return dict(offset=shift.tolist(), max_u_difference=max(float(np.max(abs(a-b))) for a,b in zip(ub,um)))

    def invalid_material():
        for args in [dict(E=0),dict(nu=.5),dict(nu=-1),dict(log_reference=0),dict(E=float('nan'))]:
            try: Material(**args)
            except ValueError: continue
            raise AssertionError(args)

    with threadpool_limits(limits=1):
        for path in sorted((Path(__file__).parent/'examples').glob('*.json')):
            check('example '+path.name, lambda p=path: example(p))
        for d,state in [(2,'plane_strain'),(2,'plane_stress'),(3,'three_dimensional')]:
            for order in [0,2]:
                check(f'translation {d}D {state} order={order}',lambda d=d,s=state,o=order: translation(d,s,o))
            check(f'translated bonded {d}D {state}',lambda d=d,s=state: translation(d,s,2,True))
        check('invalid material values', invalid_material)
        check('translated far FMM 2D',lambda: translation(2,'plane_strain',2,backend='fmm'))
        pools = threadpool_info()
        assert all(pool['num_threads']==1 for pool in pools)
    result = dict(status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',
                  cases=cases, blas_during_execution=pools)
    Path('validation').mkdir(exist_ok=True)
    Path('validation/baseline_edges.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    return 0 if result['status']=='PASS' else 1


if __name__=='__main__':
    raise SystemExit(main())
