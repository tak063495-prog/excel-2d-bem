"""Post-regression report repairs: whole-module AST proof + actual API replay."""
import ast,hashlib,json,subprocess,sys
from datetime import datetime,timezone
from pathlib import Path
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2]
SOURCE=REPO/'source/elastic_bem_unified';sys.path.insert(0,str(SOURCE))
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem import Material,Mesh,solve_model
from elasticbem.gravity_fmm import GravityFMM
from generate_examples import box_mesh
from verify_fmm_coupling import fmm_model

SCOPE='full gravity action: far hierarchy, disjoint direct near blocks and exact 2D log correction'
STORAGE='direct near CSR blocks; may be full in all-near cases'


class ReportsOnly(ast.NodeTransformer):
    def __init__(self):self.gravity=0;self.keys=[]
    def visit_Assign(self,node):
        if len(node.targets)==1 and ast.unparse(node.targets[0])=="self.report['scope']":
            assert isinstance(node.value,ast.Constant) and node.value.value==SCOPE
            self.gravity+=1;return None
        return self.generic_visit(node)
    def visit_Call(self,node):
        self.generic_visit(node)
        if isinstance(node.func,ast.Attribute) and ast.unparse(node.func)=='report.update':
            filtered=[]
            for item in node.keywords:
                if item.arg in ('explicit_global_source_matrix','explicit_dense_source_matrix','source_storage_scope'):
                    assert isinstance(item.value,ast.Constant)
                    assert item.value.value==(STORAGE if item.arg=='source_storage_scope' else False)
                    self.keys.append(item.arg)
                else:filtered.append(item)
            node.keywords=filtered
        return node


def run():
    rows=[]
    for name in ('gravity_fmm.py','fmm_elastoplastic.py'):
        path=SOURCE/'elasticbem'/name;relative=str(path.relative_to(REPO)).replace('\\','/')
        old=subprocess.check_output(['git','show',f'f693036:{relative}'],cwd=REPO)
        new=path.read_bytes();a=ReportsOnly();b=ReportsOnly()
        x=a.visit(ast.parse(old));y=b.visit(ast.parse(new))
        assert ast.dump(x,include_attributes=False)==ast.dump(y,include_attributes=False),name
        if name=='gravity_fmm.py':assert a.gravity==0 and b.gravity==1
        else:assert a.keys==['explicit_global_source_matrix'] and b.keys==['explicit_dense_source_matrix','source_storage_scope']
        rows.append(dict(file=relative,arithmetic_AST_identical=True,removed_old_report_keys=a.keys,removed_new_report_keys=b.keys))
    with threadpool_limits(1):
        with np.load(HERE/'action_arrays/gravity_2d_order0.npz',allow_pickle=False) as data:
            targets=data['targets'].copy();expected_u=data['u'].copy();expected_g=data['gradient'].copy()
        v,e,_=box_mesh(2,8,order=0);mesh=Mesh(v,e,2,0)
        op=GravityFMM(mesh,Material(dimension=2,gamma=20.,gravity_direction=(1.,2.)),targets,leaf=1,theta=.25,max_points=20_000_000)
        u,g=op.evaluate();np.testing.assert_array_equal(u,expected_u);np.testing.assert_array_equal(g,expected_g)
        assert op.report['scope']==SCOPE and not op.report['fmm_error_certified']
        folder=HERE/'coupling/plane_strain_uniform';model=json.loads((folder/'input.json').read_text(encoding='utf-8'))
        expected=json.loads((folder/'step0.json').read_text(encoding='utf-8'))['fmm']
        model['load_steps']=[.25];regions,uu,tt,report=solve_model(fmm_model(model))
        assert report['converged'] and regions[0]['coupled_history'].fingerprint()==expected['fingerprint']
        assert report['explicit_dense_source_matrix'] is False and report['source_storage_scope']==STORAGE
        assert 'explicit_global_source_matrix' not in report
        assert report['plastic_fmm'][0]['displacement']['near_density']==1.
    return dict(status='PASS',verified_at=datetime.now(timezone.utc).isoformat(),
                scope='post-regression report-only repairs; whole-module arithmetic equivalence and actual public API checks',
                module_proofs=rows,gravity_displacement_and_gradient_bitwise=True,accepted_public_coupled_history_bitwise=True,
                corrected_full_action_scope=True,all_near_full_CSR_reported=True,
                source_sha256_lf={str(p.relative_to(REPO)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (SOURCE/'elasticbem').glob('*.py')})


if __name__=='__main__':
    result=run();(HERE/'metadata_review.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n')
    print(json.dumps(dict(status=result['status'],gravity_bitwise=result['gravity_displacement_and_gradient_bitwise'],history_bitwise=result['accepted_public_coupled_history_bitwise'])))
