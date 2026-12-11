"""Exact isotropic Mohr-Coulomb material points; tensile stress is positive.

No smoothing of faces/edges/apex. Trial histories are immutable and are only
accepted explicitly. Tangent columns use physical tensor shear strains.
"""
from dataclasses import dataclass, field
from itertools import combinations
from functools import cached_property
import hashlib
import numpy as np
from scipy.optimize import nnls
from .material import Material

PAIRS=tuple((i,j) for i in range(3) for j in range(3) if i!=j)
COMPONENTS=((0,0),(1,1),(2,2),(0,1),(1,2),(2,0))


class ConstitutiveError(RuntimeError):
    def __init__(self,code,message):
        super().__init__(message);self.code=code


def vector(tensor): return np.array([tensor[i,j] for i,j in COMPONENTS])


def tensor(values):
    a=np.zeros((3,3))
    for value,(i,j) in zip(values,COMPONENTS): a[i,j]=a[j,i]=value
    return a


def _symmetric(value,name):
    a=np.array(value,dtype=float,copy=True)
    if a.shape!=(3,3) or not np.isfinite(a).all() or not np.allclose(a,a.T,atol=1e-14,rtol=1e-13):
        raise ValueError(name+' must be a finite symmetric 3x3 tensor.')
    a=(a+a.T)/2;a.setflags(write=False);return a


@dataclass(frozen=True)
class MCParameters:
    E: float=30000.
    nu: float=.3
    c: float=10.
    phi_deg: float=30.
    psi_deg: float=0.
    tensile_strength: float | None=None
    zero_psi_tension_apex: bool=False

    def __post_init__(self):
        Material(E=self.E,nu=self.nu,dimension=3)
        if not np.isfinite([self.c,self.phi_deg,self.psi_deg]).all() or self.c<0 or not 0<=self.phi_deg<90 or not 0<=self.psi_deg<=self.phi_deg:
            raise ValueError('c>=0, 0<=psi<=phi<90 degrees required.')
        if self.tensile_strength is not None: raise ValueError('Tensile cutoff is not implemented in P3; leave tensile_strength unspecified.')
        if not isinstance(self.zero_psi_tension_apex,bool) or self.zero_psi_tension_apex and self.psi_deg!=0:
            raise ValueError('Composite tension-apex flow requires explicit psi=0 and a boolean option.')
    @cached_property
    def elastic(self): return Material(E=self.E,nu=self.nu,dimension=3)
    @cached_property
    def principal_C(self):
        value=2*self.elastic.mu*np.eye(3)+self.elastic.lam*np.ones((3,3));value.setflags(write=False);return value
    @cached_property
    def yield_normals(self):
        normals=self._normals(self.phi_deg)
        value=np.vstack([normals,np.ones(3)/3]) if self.composite_apex else normals;value.setflags(write=False);return value
    @cached_property
    def flow_normals(self):
        normals=self._normals(self.psi_deg)
        value=np.vstack([normals,np.ones(3)]) if self.composite_apex else normals;value.setflags(write=False);return value
    @cached_property
    def composite_apex(self):return self.zero_psi_tension_apex and self.c==0 and self.phi_deg>0
    @cached_property
    def intercept(self): return 2*self.c*np.cos(np.deg2rad(self.phi_deg))
    @staticmethod
    def _normals(angle):
        sine=np.sin(np.deg2rad(angle));out=[]
        for i,j in PAIRS:
            n=np.zeros(3);n[i]=1+sine;n[j]=-1+sine;out.append(n)
        return np.array(out)


@dataclass(frozen=True)
class PlasticState:
    strain: np.ndarray=field(default_factory=lambda:np.zeros((3,3)))
    plastic_strain: np.ndarray=field(default_factory=lambda:np.zeros((3,3)))
    stress: np.ndarray=field(default_factory=lambda:np.zeros((3,3)))
    equivalent_plastic_strain: float=0.
    step: int=0

    def __post_init__(self):
        for name in ['strain','plastic_strain','stress']:
            object.__setattr__(self,name,_symmetric(getattr(self,name),name))
        if not isinstance(self.step,int) or self.step<0 or not np.isfinite(self.equivalent_plastic_strain) or self.equivalent_plastic_strain<0:
            raise ValueError('Invalid accepted history counters.')
    def fingerprint(self):
        h=hashlib.sha256()
        for a in [self.strain,self.plastic_strain,self.stress]: h.update(a.tobytes())
        h.update(np.float64(self.equivalent_plastic_strain).tobytes());h.update(str(self.step).encode())
        return h.hexdigest()
    def to_dict(self):
        return dict(version=1,strain=self.strain.tolist(),plastic_strain=self.plastic_strain.tolist(),
                    stress=self.stress.tolist(),equivalent_plastic_strain=self.equivalent_plastic_strain,step=self.step)
    @classmethod
    def from_dict(cls,data):
        if data.get('version')!=1: raise ValueError('Unsupported plastic-state version.')
        return cls(**{key:data[key] for key in ['strain','plastic_strain','stress','equivalent_plastic_strain','step']})


@dataclass(frozen=True)
class MaterialTrial:
    state: PlasticState
    tangent: np.ndarray | None
    multipliers: np.ndarray
    active_faces: tuple
    parent_fingerprint: str
    report: dict


def commit_trial(parent,trial):
    if parent.fingerprint()!=trial.parent_fingerprint: raise ValueError('Stale trial: accepted parent history changed.')
    if not trial.report['converged']: raise ValueError('Cannot commit an unconverged constitutive trial.')
    return trial.state


def discard_trial(parent,trial):
    if parent.fingerprint()!=trial.parent_fingerprint: raise ValueError('Trial does not belong to this history.')
    return parent


def _principal_return(trial,parameters):
    C=parameters.principal_C;F=parameters.yield_normals;G=parameters.flow_normals
    k=parameters.intercept;scale=max(1.,parameters.c,float(np.max(abs(trial))));tol=1e-10*scale
    if parameters.c==0 and parameters.phi_deg==0:
        s=np.full(3,np.mean(trial));dep=np.linalg.solve(C,trial-s)
        multipliers,residual=nnls(G.T,dep,maxiter=500)
        if residual>1e-10*max(np.linalg.norm(dep),1e-12): raise ConstitutiveError('RETURN_FAILURE','Zero-strength deviatoric flow could not be represented.')
        return s,multipliers,tuple(range(6)),np.ones((3,3))/3,'hydrostatic_line'
    if np.max(F@trial-k)<=tol:
        return trial.copy(),np.zeros(len(F)),(),np.eye(3),'elastic'
    index={pair:i for i,pair in enumerate(PAIRS)}
    branches=[('face',[(0,2)]),('edge_max',[(0,2),(1,2)]),('edge_min',[(0,1),(0,2)])]
    for branch,pairs in branches:
        active=tuple(index[p] for p in pairs);f=F[list(active)];g=G[list(active)]
        K=f@C@g.T
        try: lam=np.linalg.solve(K,f@trial-k)
        except np.linalg.LinAlgError: continue
        if np.min(lam)<-1e-12: continue
        lam=np.maximum(lam,0.);s=trial-C@g.T@lam
        if np.max(F@s-k)>tol or np.any(np.diff(s)>tol): continue
        all_lam=np.zeros(len(F));all_lam[list(active)]=lam
        J=np.eye(3)-C@g.T@np.linalg.solve(K,f)
        return s,all_lam,active,J,branch
    if parameters.phi_deg>0:
        apex=parameters.c/np.tan(np.deg2rad(parameters.phi_deg))
        s=np.full(3,apex);dep=np.linalg.solve(C,trial-s)
        multipliers,residual=nnls(G.T,dep,maxiter=500)
        if residual<=1e-10*max(np.linalg.norm(dep),1e-12):
            return s,multipliers,tuple(range(len(F))),np.zeros((3,3)),'zero_psi_tension_apex' if parameters.composite_apex and multipliers[-1]>0 else 'apex'
    raise ConstitutiveError('NO_ADMISSIBLE_RETURN','No admissible MC flow return; in particular psi=0 cannot remove a hydrostatic tensile trial above the apex.')


def _spectral_tangent(s_trial,s,J,rotation,parameters):
    """Derivative of an isotropic spectral return, including principal rotation."""
    elastic=parameters.elastic;D=np.empty((6,6));scale=max(1.,np.max(abs(s_trial)))
    for j in range(6):
        direction=rotation.T@elastic.stress(tensor(np.eye(6)[j]))@rotation
        out=np.diag(J@np.diag(direction))
        for a in range(3):
            for b in range(a):
                gap=s_trial[a]-s_trial[b]
                ratio=(s[a]-s[b])/gap if abs(gap)>64*np.finfo(float).eps*scale else .5*(J[a,a]+J[b,b]-J[a,b]-J[b,a])
                out[a,b]=out[b,a]=ratio*direction[a,b]
        D[:,j]=vector(rotation@out@rotation.T)
    return D


def _plane_stress(strain,parameters,parent):
    """Solve active planes and unknown thickness strain simultaneously.

    In-plane principal axes are independent of epsilon_zz because its elastic
    contribution is isotropic in-plane. This small augmented solve therefore
    imposes sigma_zz=0 without an outer stress-correction iteration.
    """
    elastic=parameters.elastic;C=parameters.principal_C
    F=parameters.yield_normals;G=parameters.flow_normals;k=parameters.intercept
    if parameters.c==0:
        # With sigma_zz=0, zero-cohesion MC admits only sigma=0. Isochoric
        # flow uniquely fixes thickness by preserving trace(epsilon_p). Its
        # in-plane stress map, including the origin, is identically zero.
        if parameters.psi_deg>0:
            raise ConstitutiveError('NONUNIQUE_PLANE_STRESS','Zero-cohesion dilatant plane stress has nonunique thickness history, including at zero strain.')
        full_strain=strain.copy()
        full_strain[2,2]=np.trace(parent.plastic_strain)-np.trace(strain[:2,:2])
        dep=full_strain-parent.plastic_strain
        values,rotation=np.linalg.eigh(dep);values=values[::-1];rotation=rotation[:,::-1]
        multipliers,residual=nnls(G.T,values,maxiter=500)
        if residual>1e-10*max(np.linalg.norm(values),1e-12):
            raise ConstitutiveError('RETURN_FAILURE','Zero-strength isochoric thickness flow could not be certified.')
        return full_strain,C@values,np.zeros(3),rotation,multipliers,tuple(range(6)),np.zeros((3,3)),'plane_stress_zero_strength'
    trial0=elastic.stress(strain-parent.plastic_strain)
    values,axes=np.linalg.eigh(trial0[:2,:2]);rotation=np.zeros((3,3));rotation[:2,:2]=axes;rotation[2,2]=1.
    s0=np.diag(rotation.T@trial0@rotation);a=C[:,2]
    scale=max(1.,parameters.c,np.max(abs(s0)));tol=1e-10*scale
    candidates=[]
    ezz=-s0[2]/a[2];s=s0+a*ezz
    if np.max(F@s-k)<=tol:
        candidates.append((s,ezz,np.zeros(6),(),np.eye(3),'elastic'))
    if not candidates:
        for count in [1,2,3]:
            for active in combinations(range(6),count):
                f=F[list(active)];g=G[list(active)];B=C@g.T
                matrix=np.block([[f@B,(-f@a)[:,None]],[B[2:3],np.array([[-a[2]]])]])
                rhs=np.r_[f@s0-k,s0[2]]
                if np.linalg.matrix_rank(matrix)<count+1: continue
                solution=np.linalg.solve(matrix,rhs);lam=solution[:-1];ezz=solution[-1]
                if np.min(lam)<-1e-12: continue
                lam=np.maximum(lam,0.);s=s0+a*ezz-B@lam
                if abs(s[2])>tol or np.max(F@s-k)>tol: continue
                multipliers=np.zeros(6);multipliers[list(active)]=lam
                K=f@B
                if np.linalg.matrix_rank(K)<count: continue
                J=np.eye(3)-B@np.linalg.solve(K,f)
                candidates.append((s,ezz,multipliers,active,J,'plane_stress_active'))
    if not candidates: raise ConstitutiveError('NO_PLANE_STRESS_RETURN','No certified MC plane-stress return.')
    first=candidates[0]
    strain_scale=max(np.linalg.norm(strain),np.linalg.norm(parent.plastic_strain),parameters.c/parameters.E,abs(first[1]),1e-12)
    for candidate in candidates[1:]:
        if np.linalg.norm(candidate[0]-first[0])>1e-8*scale or abs(candidate[1]-first[1])>1e-10*strain_scale:
            raise ConstitutiveError('NONUNIQUE_PLANE_STRESS','Plane-stress return admits different stresses or thickness histories; no arbitrary branch committed.')
    s,ezz,multipliers,active,J,branch=first
    full_strain=strain.copy();full_strain[2,2]=ezz
    s_trial=s0+a*ezz
    D=_spectral_tangent(s_trial,s,J,rotation,parameters)
    if abs(D[2,2])<1e-12*parameters.E:
        raise ConstitutiveError('SINGULAR_PLANE_STRESS_TANGENT','Thickness tangent cannot be condensed uniquely.')
    inplane=[0,1,3]
    condensed=D[np.ix_(inplane,inplane)]-np.outer(D[inplane,2],D[2,inplane])/D[2,2]
    return full_strain,s_trial,s,rotation,multipliers,active,condensed,branch


def integrate(strain,parameters,parent=None,state='three_dimensional',*,need_tangent=True):
    parent=PlasticState() if parent is None else parent
    before=parent.fingerprint();value=np.asarray(strain,float)
    if state not in ('three_dimensional','plane_strain','plane_stress'): raise ValueError('Unsupported strain state.')
    if parameters.zero_psi_tension_apex and state=='plane_stress':raise ValueError('Composite tension-apex flow supports plane strain and 3D only.')
    d=3 if state=='three_dimensional' else 2
    if value.shape!=(d,d) or not np.isfinite(value).all() or not np.allclose(value,value.T,atol=1e-14,rtol=1e-13):
        raise ValueError('Finite symmetric total-strain tensor matching state required.')
    epsilon=np.zeros((3,3));epsilon[:d,:d]=(value+value.T)/2
    if d==2 and (np.any(parent.plastic_strain[:2,2]!=0) or np.any(parent.plastic_strain[2,:2]!=0)):
        raise ValueError('Antiplane plastic history is not supported by a 2D point.')
    if state=='plane_stress':
        epsilon,s_trial,s,rotation,multipliers,active,D,branch=_plane_stress(epsilon,parameters,parent)
    else:
        trial=parameters.elastic.stress(epsilon-parent.plastic_strain)
        s_trial,rotation=np.linalg.eigh(trial);s_trial=s_trial[::-1];rotation=rotation[:,::-1]
        s,multipliers,active,J,branch=_principal_return(s_trial,parameters)
        D=_spectral_tangent(s_trial,s,J,rotation,parameters) if need_tangent else None
        if state=='plane_strain' and D is not None: D=D[np.ix_([0,1,3],[0,1,3])]
    flow=parameters.flow_normals.T@multipliers
    dep=rotation@np.diag(flow)@rotation.T
    dep=(dep+dep.T)/2
    ep=parent.plastic_strain+dep
    stress=rotation@np.diag(s)@rotation.T
    stress=(stress+stress.T)/2
    if np.ptp(s)==0: stress=s[0]*np.eye(3)
    reconstructed=parameters.elastic.stress(epsilon-ep)
    scale=max(1.,parameters.c,float(np.max(abs(s))))
    f=parameters.yield_normals@s-parameters.intercept
    residual=float(np.linalg.norm(reconstructed-stress)/scale)
    violation=float(max(0.,np.max(f))/scale)
    complementarity=float(np.max(abs(multipliers*f))/(scale*max(np.linalg.norm(multipliers),1e-12)))
    plane_constraint=float(np.max(abs(stress[2]))/scale) if state=='plane_stress' else 0.
    if max(residual,violation,complementarity,plane_constraint)>1e-8 or D is not None and not np.isfinite(D).all():
        raise ConstitutiveError('LOCAL_TOLERANCE_UNMET','Constitutive consistency/complementarity/tangent check failed.')
    dev=dep-np.trace(dep)*np.eye(3)/3
    candidate=PlasticState(epsilon,ep,stress,parent.equivalent_plastic_strain+float(np.sqrt(2*np.sum(dev*dev)/3)),parent.step+1)
    if D is not None:D=np.array(D);D.setflags(write=False)
    multipliers=np.array(multipliers);multipliers.setflags(write=False)
    assert parent.fingerprint()==before
    report=dict(converged=True,state=state,branch=branch,normalized_constitutive_residual=residual,
                normalized_yield_violation=violation,normalized_complementarity=complementarity,
                normalized_plane_stress_constraint=plane_constraint,
                tangent_computed=D is not None,
                plastic_work_increment_kPa=float(np.sum(stress*dep)),
                tangent_components=['xx','yy','zz','xy','yz','zx'] if d==3 else ['xx','yy','xy'],
                tangent_strain_convention='physical tensor shear, not engineering shear',
                thickness_strain=float(epsilon[2,2]),principal_trial=s_trial.tolist(),principal_stress=s.tolist())
    return MaterialTrial(candidate,D,multipliers,tuple(PAIRS[i] if i<6 else ('tension_apex',) for i in active),before,report)
