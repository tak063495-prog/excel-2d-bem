"""Executable compatibility proof for the P7 opt-in/default dispatch boundary.

This checks arithmetic compatibility, not completion of the whole P7 gate.
The post-regression review records its separate phase decision and findings.
"""
import ast,copy,hashlib,json,subprocess
from pathlib import Path

HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2]
BASE='b5d6176941b271d921fa3316cbaaa2b7d69a86db'
PREFIX='source/elastic_bem_unified/elasticbem/'


def dump(value):return ast.dump(value,include_attributes=False)


def default_module(tree):
    tree=copy.deepcopy(tree)
    cls=next(v for v in tree.body if isinstance(v,ast.ClassDef) and v.name=='DenseElastoplasticProblem')
    method=next(v for v in cls.body if isinstance(v,ast.FunctionDef) and v.name=='_validate_backend')
    init=next(v for v in cls.body if isinstance(v,ast.FunctionDef) and v.name=='__init__')
    positions=[i for i,v in enumerate(init.body) if isinstance(v,ast.Expr) and isinstance(v.value,ast.Call)
               and isinstance(v.value.func,ast.Attribute) and v.value.func.attr=='_validate_backend']
    assert len(positions)==1
    i=positions[0];init.body[i:i+1]=copy.deepcopy(method.body);cls.body.remove(method)
    target=ast.parse("method=='reduced_fmm'",mode='eval').body
    class RemoveOptIn(ast.NodeTransformer):
        def __init__(self):self.removed=0
        def visit_If(self,node):
            self.generic_visit(node)
            if dump(node.test)==dump(target):self.removed+=1;return node.orelse
            return node
    transform=RemoveOptIn();tree=transform.visit(tree);assert transform.removed==1
    return tree


def run():
    paths=subprocess.check_output(['git','ls-tree','-r','--name-only',BASE,'--',PREFIX],cwd=REPO,text=True).splitlines()
    rows=[]
    for name in paths:
        if not name.endswith('.py'):continue
        old=subprocess.check_output(['git','show',f'{BASE}:{name}'],cwd=REPO).replace(b'\r\n',b'\n')
        current=(REPO/name).read_bytes().replace(b'\r\n',b'\n')
        if name.endswith('/elastoplastic.py'):
            assert dump(ast.parse(old))==dump(default_module(ast.parse(current)))
            check='entire default module AST identical after inlining unchanged backend validation and removing only new opt-in dispatch'
        else:
            assert old==current,name
            check='canonical LF bytes identical'
        rows.append(dict(file=name,proof=check,baseline_sha256=hashlib.sha256(old).hexdigest(),current_sha256=hashlib.sha256(current).hexdigest()))
    parsed=[]
    for path in sorted((REPO/PREFIX).glob('*.py')):
        compile(path.read_text(encoding='utf-8'),str(path),'exec');parsed.append(str(path.relative_to(REPO)))
    return dict(status='PASS',scope='default arithmetic compatibility only; separate phase review required',base_sha=BASE,preexisting_modules=rows,compiled_modules=parsed)


if __name__=='__main__':
    result=run();(HERE/'default_arithmetic_equivalence.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n')
    print(json.dumps(dict(status=result['status'],preexisting_modules=len(result['preexisting_modules']),compiled_modules=len(result['compiled_modules']))))
