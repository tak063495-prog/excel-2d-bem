import ast,copy,json,subprocess
from pathlib import Path

REPO=Path(__file__).resolve().parents[3]
ROOT=REPO/'source/elastic_bem_unified/elasticbem'
def prior(path,sha='1fbccad'):
    return ast.parse(subprocess.check_output(['git','show',sha+':'+str(path.relative_to(REPO)).replace('\\','/')],cwd=REPO,text=True))
def function(tree,name):
    return next(n for n in ast.walk(tree) if isinstance(n,ast.FunctionDef) and n.name==name)
def same(a,b):return ast.dump(a)==ast.dump(b)

class ThreeD(ast.NodeTransformer):
    def visit_If(self,node):
        test=ast.unparse(node.test)
        if test in ('d == 2','own and d == 2'):return None
        if test=='problem.d == 2':return node.orelse
        return self.generic_visit(node)
    def visit_IfExp(self,node):
        if ast.unparse(node.test)=="self.d == 2 and all(r['mesh'].planar)":return node.orelse
        return self.generic_visit(node)

class InlineDefaultSources(ast.NodeTransformer):
    def visit_Call(self,node):
        self.generic_visit(node);name=ast.unparse(node.func)
        if name=='self._certify_source_displacement':return ast.Subscript(ast.Call(ast.Name('source_displacement',ast.Load()),node.args,node.keywords),ast.Constant(0),ast.Load())
        if name=='self._certify_source_stress':return ast.Attribute(ast.Call(ast.Name('source_fields',ast.Load()),node.args,node.keywords),'stress',ast.Load())
        return node

class SuccessOnly(ast.NodeTransformer):
    def visit_Try(self,node):
        return [self.visit(n) for n in node.body+node.orelse]

def check():
    checks={}
    for file,name in [('plastic_matrices.py','constant_source_matrices'),('adaptive_problem.py','_assemble'),('adaptive_support.py','_fields')]:
        path=ROOT/file;a=function(prior(path),name);b=ThreeD().visit(copy.deepcopy(function(ast.parse(path.read_text()),name)))
        checks['3D numeric AST '+file+':'+name]=same(a,b)
    path=ROOT/'elastoplastic.py';a=function(prior(path),'certify');b=InlineDefaultSources().visit(copy.deepcopy(function(ast.parse(path.read_text()),'certify')))
    checks['P4 physical arithmetic unchanged after inlining default source hooks']=same(a,b)
    for name in ['trial','commit','boundary_fields','sources']:
        checks['P4 '+name+' unchanged from main']=same(function(prior(path,'ab6b774'),name),function(ast.parse(path.read_text()),name))
    path=ROOT/'adaptive_support.py';a=function(prior(path),'_monitor');b=copy.deepcopy(function(ast.parse(path.read_text()),'_monitor'))
    b.body=b.body[3:]
    def targets(node):return [n.id for target in node.targets for n in ast.walk(target) if isinstance(n,ast.Name)] if isinstance(node,ast.Assign) else []
    b.body=[n for n in b.body if not set(targets(n))&{'sampling_key','field_cache','saved_fields','point_count'} and not (isinstance(n,ast.If) and any(isinstance(v,ast.Name) and v.id=='field_cache' for v in ast.walk(n.test)))]
    old_loop=next(n for n in a.body if isinstance(n,ast.For) and ast.unparse(n.target)=='frame')
    loop=next(n for n in b.body if isinstance(n,ast.For) and ast.unparse(n.target)=='frame');loop.body=[copy.deepcopy(old_loop.body[0])]+loop.body[2:]
    b.body.pop(-2);assignment=b.body.pop(-2);b.body[-1].value.elts[1]=assignment.value
    checks['uncached material-path monitor numerical body unchanged']=same(a,b)
    for name in ['_replay','_refined_model']:
        path=ROOT/'adaptive_support.py';a=SuccessOnly().visit(copy.deepcopy(function(prior(path,'e047137'),name)));b=SuccessOnly().visit(copy.deepcopy(function(ast.parse(path.read_text()),name)))
        checks['geometry guard successful path unchanged '+name]=same(a,b)
    return checks

if __name__=='__main__':
    result=check();print(json.dumps(result));assert all(result.values())
