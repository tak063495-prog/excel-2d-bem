"""Explicit process-parallel P8 point evaluation; unchanged point quadrature.

Workers split query points only. Each point executes the same production
routine with BLAS=1, preserving its element/summation order. No quadrature,
physical gate or source certificate is bypassed.
"""
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from threadpoolctl import threadpool_limits
from .benchmark_problem import BenchmarkProblem
from .interior_maps import BoundaryStrainMap
from .precision import fields
from .adaptive_support import AdaptiveSolver

_CONTEXT=None
_THREAD_LIMIT=None


def _initialize(context):
    global _CONTEXT,_THREAD_LIMIT
    _CONTEXT=context;_THREAD_LIMIT=threadpool_limits(1)


def _evaluate(points):
    kind,args=_CONTEXT
    if kind=='strain':return BoundaryStrainMap(points,*args)
    if kind=='field':return fields(points,*args)
    region,u,t,policy=args;evaluator=object.__new__(AdaptiveSolver);evaluator.policy=policy
    return evaluator._constant_fields2d(points,region,u,t)


def point_jobs(points,workers,kind,args):
    chunks=[p for p in np.array_split(np.asarray(points),min(workers,len(points))) if len(p)]
    with ProcessPoolExecutor(max_workers=len(chunks),mp_context=multiprocessing.get_context('spawn'),initializer=_initialize,initargs=((kind,args),)) as pool:
        return list(pool.map(_evaluate,chunks))


def parallel_fields(points,workers,mesh,mat,u,t,policy=None):
    pieces=point_jobs(points,workers,'field',(mesh,mat,u,t,policy))
    return np.concatenate([p[0] for p in pieces]),np.concatenate([p[1] for p in pieces]),[r for p in pieces for r in p[2]]


class ParallelBenchmarkProblem(BenchmarkProblem):
    def __init__(self,model,boundary_bundle=None):
        workers=model.get('nonlinear',{}).get('point_workers',1)
        if not isinstance(workers,int) or isinstance(workers,bool) or not 1<=workers<=4:raise ValueError('Explicit point_workers integer in [1,4] required.')
        self.point_workers=workers;super().__init__(model,boundary_bundle)

    def _point_strains(self,uu,tt,gravity=False):
        if self.point_workers==1:return super()._point_strains(uu,tt,gravity)
        out=np.zeros((self.m,self.ke))
        for k,r in enumerate(self.regions):
            ids=self.region_cells[k]
            if not ids:continue
            if k not in self._strain_maps:
                scale=max([s for kind,nodes,c,s in self.groups if any(a==k for a,i in nodes)] or [r['mat'].E/r['mesh'].scale])
                points=self._cell_points(ids);pieces=point_jobs(points,self.point_workers,'strain',(r['mesh'],r['mat'],self.length,scale*self.length))
                mapping=object.__new__(BoundaryStrainMap);mapping.points=points.copy()
                mapping.U=np.concatenate([v.U for v in pieces]);mapping.T=np.concatenate([v.T for v in pieces]);mapping.body=np.concatenate([v.body for v in pieces])
                mapping.reports=[report for v in pieces for report in v.reports];self._strain_maps[k]=mapping
            out[ids]=self._strain_maps[k].apply(uu[k],tt[k],gravity).reshape(len(ids),self.ke)
        return out.ravel()

    def _certify_boundary_fields(self,points,mesh,mat,u,t):
        if self.point_workers==1:return super()._certify_boundary_fields(points,mesh,mat,u,t)
        from .precision import QuadraturePolicy
        policy=QuadraturePolicy(batch_far_2d=self.model.get('nonlinear',{}).get('batch_far_fields',False))
        return parallel_fields(points,self.point_workers,mesh,mat,u,t,policy)

    def monitor_fields(self,query,region,u,t,policy):
        if self.point_workers==1:
            evaluator=object.__new__(AdaptiveSolver);evaluator.policy=policy
            return evaluator._constant_fields2d(query,region,u,t)
        # Strip dense boundary operators: the independent field evaluator only
        # needs mesh/material and sources carried by the exported mesh.
        compact=dict(mesh=region['mesh'],mat=region['mat'])
        pieces=point_jobs(query,self.point_workers,'constant',(compact,u,t,policy))
        return np.concatenate([p[0] for p in pieces]),np.concatenate([p[1] for p in pieces]),[r for p in pieces for r in p[2]]


def benchmark_problem(model,*,boundary_bundle=None):
    workers=model.get('nonlinear',{}).get('point_workers',1)
    if not isinstance(workers,int) or isinstance(workers,bool) or not 1<=workers<=4:raise ValueError('Explicit point_workers integer in [1,4] required.')
    if any(s.get('degree',0)!=0 for r in model.get('regions',[]) for s in r.get('plastic_support',[])):
        from .polynomial_problem import PolynomialBenchmarkProblem
        return PolynomialBenchmarkProblem(model,boundary_bundle=boundary_bundle)
    problem=BenchmarkProblem if workers==1 else ParallelBenchmarkProblem
    return problem(model,boundary_bundle=boundary_bundle)
