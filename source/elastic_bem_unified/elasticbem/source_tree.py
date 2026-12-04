"""Separate conservative source-envelope and arbitrary-target trees for P7.

Unlike InteractionPlan, a source ID owns its entire support, not a boundary
field basis. Every target/source pair belongs to exactly one near/far block.
"""
from dataclasses import dataclass,field
import hashlib,json
import numpy as np


@dataclass
class SourceNode:
    ids: np.ndarray
    center: np.ndarray
    half0: float
    half: float
    level: int
    number: int
    children: list=field(default_factory=list)


class SourceTargetPlan:
    def __init__(self,targets,source_centers,source_bounds,leaf=16,theta=.6,max_depth=20):
        if any(np.iscomplexobj(v) for v in (targets,source_centers,source_bounds)):raise ValueError('Real source/target geometry required.')
        targets=np.array(targets,float,copy=True);centers=np.array(source_centers,float,copy=True);bounds=np.array(source_bounds,float,copy=True)
        if targets.ndim!=2 or targets.shape[1] not in (2,3) or not len(targets) or centers.ndim!=2 or centers.shape[1]!=targets.shape[1] or not len(centers) or bounds.shape!=(len(centers),2,targets.shape[1]):raise ValueError('Nonempty matching 2D/3D target/source arrays required.')
        if not all(np.isfinite(v).all() for v in (targets,centers,bounds)) or np.any(bounds[:,0]>bounds[:,1]):raise ValueError('Finite ordered source bounds required.')
        if not isinstance(leaf,int) or isinstance(leaf,bool) or leaf<1 or not isinstance(max_depth,int) or isinstance(max_depth,bool) or not 1<=max_depth<=30 or not np.isfinite(theta) or not 0<theta<1:raise ValueError('Invalid source-tree leaf/theta/depth controls.')
        self.dimension=d=targets.shape[1];self.origin=bounds[0,0].copy();self.targets=targets-self.origin;self.centers=centers-self.origin;self.bounds=bounds-self.origin
        lo=np.minimum(np.minimum(self.targets.min(axis=0),self.bounds[:,0].min(axis=0)),self.centers.min(axis=0));hi=np.maximum(np.maximum(self.targets.max(axis=0),self.bounds[:,1].max(axis=0)),self.centers.max(axis=0));span=float(max(hi-lo))
        if not np.isfinite(span) or span<=0:raise ValueError('Positive finite common tree extent required.')
        tolerance=32*np.finfo(float).eps*max(span,float(np.max(abs(centers))))
        if np.any(centers<bounds[:,0]-tolerance) or np.any(centers>bounds[:,1]+tolerance):raise ValueError('Source center must lie within its conservative envelope.')
        # Dyadic boxes give exact translation templates without rounded cache
        # keys. Round only box padding upward; physical points stay unchanged.
        self.half0=float(np.ldexp(1.,np.frexp(span)[1]-1));quantum=self.half0*2.**-40
        if not np.isfinite(self.half0) or quantum==0:raise ValueError('Tree extent is outside the floating point range.')
        center_step=self.half0*2.**-max_depth
        self.center=np.rint((lo+(hi-lo)/2)/center_step)*center_step
        if np.any(lo<self.center-self.half0) or np.any(hi>self.center+self.half0):
            self.half0*=2;quantum=self.half0*2.**-40;center_step=self.half0*2.**-max_depth;self.center=np.rint((lo+(hi-lo)/2)/center_step)*center_step
        self.theta=float(theta);self.leaf=leaf
        self.target_nodes=[];self.source_nodes=[];self.target_leaves=[];self.source_leaves=[];self.near=[];self.far=[]
        bits=2**np.arange(d)
        def build(ids,center,half,level,source):
            nodes=self.source_nodes if source else self.target_nodes;leaves=self.source_leaves if source else self.target_leaves;points=self.centers if source else self.targets
            split=len(ids)>leaf and level<max_depth
            if not split:
                lower=self.bounds[ids,0].min(axis=0) if source else points[ids].min(axis=0)
                upper=self.bounds[ids,1].max(axis=0) if source else points[ids].max(axis=0)
                center=lower+(upper-lower)/2
            node=SourceNode(ids,center,half,0.,level,len(nodes));nodes.append(node)
            if split:
                code=((points[ids]>center).astype(int)*bits).sum(axis=1)
                for octant in np.unique(code):
                    selected=ids[code==octant];side=((octant&bits)>0).astype(int)
                    node.children.append(build(selected,center+(2*side-1)*half/2,half/2,level+1,source))
            else:leaves.append(node)
            actual=float(np.max(abs((self.bounds[ids] if source else points[ids,None])-center)))
            required=max([actual]+[float(max(abs(c.center-center)))+c.half for c in node.children])
            node.half=(np.ceil(required/quantum)+1)*quantum
            if not np.isfinite(node.half) or actual>node.half:raise ValueError('Conservative tree envelope could not be represented.')
            return node
        self.target_root=build(np.arange(len(targets)),self.center.copy(),self.half0,0,False)
        self.source_root=build(np.arange(len(centers)),self.center.copy(),self.half0,0,True)
        def walk(a,b):
            distance=np.hypot.reduce(a.center-b.center)
            if distance>0 and np.sqrt(d)*(a.half+b.half)<theta*distance:self.far.append((a,b))
            elif not a.children and not b.children:self.near.append((a,b))
            elif a.children and (not b.children or a.half0>=b.half0):
                for child in a.children:walk(child,b)
            else:
                for child in b.children:walk(a,child)
        walk(self.target_root,self.source_root)
        h=hashlib.sha256(json.dumps(dict(algorithm='dyadic_partition_nested_tight_envelopes_v1',leaf=leaf,theta=theta,max_depth=max_depth,dimension=d),sort_keys=True).encode())
        for array in (self.targets,self.centers,self.bounds):h.update(array.tobytes());array.setflags(write=False)
        self.signature=h.hexdigest();self.origin.setflags(write=False);self.center.setflags(write=False)
        for node in self.target_nodes+self.source_nodes:node.ids.setflags(write=False);node.center.setflags(write=False)

    def key(self,target,source):
        # Exact geometry keys: rounded offsets can alias small deep boxes.
        return (target.half,source.half,tuple(source.center-target.center))

    def stats(self):
        return dict(targets=len(self.targets),sources=len(self.centers),target_nodes=len(self.target_nodes),source_nodes=len(self.source_nodes),
                    near_blocks=len(self.near),far_blocks=len(self.far),near_pairs=sum(len(a.ids)*len(b.ids) for a,b in self.near),
                    far_pairs=sum(len(a.ids)*len(b.ids) for a,b in self.far),conservative_whole_source_envelopes=True,signature=self.signature)
