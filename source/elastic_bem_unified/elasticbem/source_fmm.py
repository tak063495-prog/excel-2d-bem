"""P7 Kelvin Chebyshev hierarchy for separate sources and arbitrary targets.

This engine evaluates far fields only. Callers own the exclusive direct near
blocks and source-specific polynomial/local terms; no dense global map is built.
"""
from collections import OrderedDict
from dataclasses import asdict
import hashlib,json,time
import numpy as np
from .tree import Chebyshev
from .source_tree import SourceTargetPlan
from .material import kernels,gradients


class SourceFMM:
    def __init__(self,plan,mat,p=None,mode='both',cache_mb=128.,memory_mb=512.,source_kind='surface',target_kind='interior',degree=0,accuracy_tag='initial'):
        if not isinstance(plan,SourceTargetPlan) or mat.dimension!=plan.dimension:raise ValueError('Matching source plan/material required.')
        if mode not in ('displacement','gradient','both') or not isinstance(degree,int) or isinstance(degree,bool) or not 0<=degree<=2:raise ValueError('Invalid FMM field mode/polynomial degree.')
        if not np.isfinite([cache_mb,memory_mb]).all() or cache_mb<0 or memory_mb<=0:raise ValueError('Finite FMM cache and memory budgets required.')
        if not all(isinstance(v,str) and v for v in (source_kind,target_kind,accuracy_tag)):raise ValueError('Nonempty source/target/accuracy tags required.')
        self.plan=plan;self.mat=mat;self.d=d=mat.dimension;self.cheb=Chebyshev((6 if d==2 else 4) if p is None else p,d);self.q=q=self.cheb.q;self.mode=mode
        self.out=(d if mode=='displacement' else d*d if mode=='gradient' else d+d*d)
        self.memory_budget=int(memory_mb*1024**2);self.requested_cache=int(cache_mb*1024**2);self.cache_limit=0;self.cache=OrderedDict();self.cache_size=0;self.hits=0;self.misses=0
        context=dict(plan=plan.signature,material=asdict(mat),p=self.cheb.p,mode=mode,degree=degree,source_kind=source_kind,target_kind=target_kind,accuracy=accuracy_tag)
        self.signature=hashlib.sha256(json.dumps(context,sort_keys=True,allow_nan=False).encode()).hexdigest()
        self.matrix_bytes=8*q*q*self.out*d
        # Preserve the existing construction admission check; the all-near
        # fast path below still avoids allocating the estimated hierarchy.
        self.base_bytes=8*q*q*(len(plan.source_nodes)+len(plan.target_nodes)-2)+8*len(plan.targets)*q
        if self.base_bytes+3*self.matrix_bytes>self.memory_budget:raise MemoryError('Source FMM hierarchy exceeds the memory budget.')
        self.source_transfer={};self.target_transfer={};self.target_basis={}
        if plan.far:
            for nodes,maps in [(plan.source_nodes,self.source_transfer),(plan.target_nodes,self.target_transfer)]:
                for node in nodes:
                    maps[node.number]=[(child.number,self.cheb.basis((child.center-node.center)+child.half*self.cheb.grid,np.zeros(d),node.half)) for child in node.children]
            for node in plan.target_leaves:self.target_basis[node.number]=self.cheb.basis(plan.targets[node.ids],node.center,node.half)
        groups={}
        for a,b in plan.far:groups.setdefault(plan.key(a,b),[]).append((a,b))
        self.groups=[(items[0][0],items[0][1],np.array([a.number for a,b in items]),np.array([b.number for a,b in items])) for items in groups.values()]
        self.last_counts={};self.last_seconds=0.

    def _limit_cache(self,limit):
        self.cache_limit=max(0,int(limit))
        while self.cache and self.cache_size>self.cache_limit:
            _,value=self.cache.popitem(last=False);self.cache_size-=value.nbytes

    def translation(self,a,b):
        key=self.plan.key(a,b)
        if key in self.cache:self.hits+=1;self.cache.move_to_end(key);return self.cache[key]
        self.misses+=1;d=self.d;q=self.q
        # Compute in the target-node frame rather than subtracting large node
        # coordinates inside the kernel. The exact key includes both radii.
        x=a.half*self.cheb.grid;y=(b.center-a.center)+b.half*self.cheb.grid;parts=[]
        if self.mode!='gradient':parts.append(kernels(x,y,self.mat,traction=False)[0])
        if self.mode!='displacement':
            derivative=np.array([gradients(v,y,np.zeros_like(y),self.mat,traction=False)[0] for v in x])
            parts.append(derivative.transpose(0,1,2,4,3).reshape(q,q,d*d,d))
        K=np.ascontiguousarray(np.concatenate(parts,axis=2).transpose(0,2,1,3).reshape(q*self.out,q*d))
        if K.nbytes<=self.cache_limit:
            while self.cache and self.cache_size+K.nbytes>self.cache_limit:
                _,value=self.cache.popitem(last=False);self.cache_size-=value.nbytes
            self.cache[key]=K;self.cache_size+=K.nbytes
        return K

    def far(self,leaf_moments,channels=1):
        if not isinstance(channels,int) or isinstance(channels,bool) or channels<1 or not isinstance(leaf_moments,dict):raise ValueError('Positive channel count and leaf moment dictionary required.')
        start=time.perf_counter();q=self.q;d=self.d;plan=self.plan;C=channels
        if not self.groups:
            if 8*len(plan.targets)*C*self.out>self.memory_budget:
                raise MemoryError('Source FMM channel workspace exceeds the memory budget.')
            allowed={n.number for n in plan.source_leaves}
            if not set(leaf_moments)<=allowed:raise ValueError('Moments must belong to source leaves only.')
            for value in leaf_moments.values():
                if np.iscomplexobj(value):raise ValueError('Real finite multipole moments required.')
                value=np.asarray(value,float)
                if value.shape!=(q,C,d) or not np.isfinite(value).all():
                    raise ValueError('Multipole moment shape/values do not match the hierarchy.')
            self.last_counts=dict(P2M=0,M2M=0,M2L=0,L2L=0,L2P=0,P2P=0)
            output=np.zeros((len(plan.targets),C,self.out))
            self.last_seconds=time.perf_counter()-start
            return output
        largest=max([len(targets) for a,b,targets,sources in self.groups] or [1])
        workspace=8*q*C*(len(plan.source_nodes)*d+len(plan.target_nodes)*self.out+largest*self.out)+8*len(plan.targets)*C*self.out
        required=self.base_bytes+3*self.matrix_bytes+3*workspace
        if required>self.memory_budget:raise MemoryError('Source FMM channel workspace exceeds the memory budget.')
        self._limit_cache(min(self.requested_cache,self.memory_budget-required))
        allowed={n.number for n in plan.source_leaves}
        if not set(leaf_moments)<=allowed:raise ValueError('Moments must belong to source leaves only.')
        M=np.zeros((len(plan.source_nodes),q,C,d));L=np.zeros((len(plan.target_nodes),q,C,self.out));p2m=m2m=m2l=0
        for number,value in leaf_moments.items():
            if np.iscomplexobj(value):raise ValueError('Real finite multipole moments required.')
            value=np.asarray(value,float)
            if value.shape!=(q,C,d) or not np.isfinite(value).all():raise ValueError('Multipole moment shape/values do not match the hierarchy.')
            M[number]=value;p2m+=1
        for node in reversed(plan.source_nodes):
            for child,B in self.source_transfer[node.number]:M[node.number]+=(B.T@M[child].reshape(q,-1)).reshape(q,C,d);m2m+=1
        for a,b,targets,sources in self.groups:
            active=np.any(M[sources]!=0,axis=(1,2,3))
            if not np.any(active):continue
            targets=targets[active];sources=sources[active]
            data=M[sources].transpose(0,2,1,3).reshape(len(sources)*C,q*d)
            value=(data@self.translation(a,b).T).reshape(len(sources),C,q,self.out).transpose(0,2,1,3)
            np.add.at(L,targets,value);m2l+=len(sources)
        for node in plan.target_nodes:
            for child,B in self.target_transfer[node.number]:L[child]+=(B@L[node.number].reshape(q,-1)).reshape(q,C,self.out)
        output=np.zeros((len(plan.targets),C,self.out))
        for node in plan.target_leaves:output[node.ids]=np.einsum('nq,qco->nco',self.target_basis[node.number],L[node.number])
        if not np.isfinite(output).all():raise RuntimeError('Nonfinite source FMM far action; no certified value.')
        self.last_seconds=time.perf_counter()-start
        self.last_counts=dict(P2M=p2m,M2M=m2m,M2L=m2l,L2L=len(plan.target_nodes)-1,L2P=len(plan.target_leaves),P2P=0)
        return output

    def stats(self):
        geometry=self.plan.stats();geometry['plan_signature']=geometry.pop('signature')
        return dict(**geometry,p=self.cheb.p,mode=self.mode,signature=self.signature,hierarchy_MB=self.base_bytes/1024**2 if self.groups else 0.,
                    m2l_cache_MB=self.cache_size/1024**2,cache_hits=self.hits,cache_misses=self.misses,translations=len(self.groups),
                    last_counts=self.last_counts,last_far_seconds=self.last_seconds,scope='far fields only; caller adds disjoint direct near action and local terms',global_dense_matrix=False)
