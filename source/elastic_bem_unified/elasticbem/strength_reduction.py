"""Fixed-partition SRM with separate gravity and strength history.

Only c and tan(phi) are reduced; psi=0 is required. Elastic/source maps stay
fixed. Every accepted frame owns its full material state. A failed equilibrium
is UNDETERMINED and supplies neither a collapse factor nor an upper Fs bound.
The caller must establish spatial, increment and mechanism convergence.
"""
from contextlib import contextmanager
from dataclasses import dataclass,replace
import hashlib,json
import numpy as np
from .benchmark_problem import BenchmarkProblem
from .constitutive_mc import PlasticState
from .elastoplastic import CoupledState,NonlinearError


def _positive(value):
    if isinstance(value,(bool,np.bool_)) or not np.isscalar(value) or not np.isfinite(value) or value<=0:
        raise ValueError('Finite positive strength reduction factor required.')
    return float(value)


@dataclass(frozen=True)
class SRMFrame:
    strength_factor: float
    kind: str
    coupled: CoupledState

    def __post_init__(self):
        object.__setattr__(self,'strength_factor',_positive(self.strength_factor))
        if self.kind not in ('initial','gravity','strength'):raise ValueError('Unknown SRM frame kind.')

    def to_dict(self):
        return dict(strength_factor=self.strength_factor,kind=self.kind,coupled=self.coupled.to_dict())


@dataclass(frozen=True)
class SRMState:
    signature: str
    frames: tuple

    def __post_init__(self):
        object.__setattr__(self,'frames',tuple(self.frames))
        if not self.frames:raise ValueError('SRM history requires an initial frame.')

    @property
    def current(self):return self.frames[-1]

    def fingerprint(self):
        h=hashlib.sha256(self.signature.encode())
        for f in self.frames:
            h.update(f.kind.encode());h.update(np.float64(f.strength_factor).tobytes());h.update(f.coupled.fingerprint().encode())
        return h.hexdigest()

    def to_dict(self):
        return dict(version=1,signature=self.signature,frames=[f.to_dict() for f in self.frames],fingerprint=self.fingerprint())


@dataclass(frozen=True)
class SRMTrial:
    candidate: SRMState
    parent_fingerprint: str
    report: dict


class StrengthReduction:
    def __init__(self,model,initial_strength_factor=1.,*,boundary_bundle=None):
        self.initial_strength_factor=_positive(initial_strength_factor)
        from .parallel_benchmark import benchmark_problem
        self.problem=benchmark_problem(model,boundary_bundle=boundary_bundle)
        if not self.problem.m:raise ValueError('SRM requires MC material points.')
        if any(p.psi_deg!=0 for _,_,p in self.problem.bindings):raise ValueError('SRM currently requires fixed psi=0.')
        if any(np.any(u) or np.any(t) for u,t in zip(self.problem.u0,self.problem.t0)):
            raise ValueError('Separate gravity ramp requires zero prescribed mechanical loads/displacements.')
        identity=dict(model_signature=self.problem.signature,initial_strength_factor=self.initial_strength_factor,
                      reduction='c/F; atan(tan(phi)/F); psi=0',version=1)
        self.signature=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
        self._base_bindings=tuple(self.problem.bindings)

    @contextmanager
    def _strength(self,factor):
        factor=_positive(factor);p=self.problem;before=p.bindings
        try:
            p.bindings=[(k,cell,replace(mat,c=mat.c/factor,
                         phi_deg=float(np.rad2deg(np.arctan(np.tan(np.deg2rad(mat.phi_deg))/factor)))))
                        for k,cell,mat in self._base_bindings]
            yield p
        finally:p.bindings=before

    def initial_state(self):
        return SRMState(self.signature,(SRMFrame(self.initial_strength_factor,'initial',self.problem.initial_state()),))

    def _check(self,state):
        if not isinstance(state,SRMState) or state.signature!=self.signature:raise ValueError('SRM history belongs to another model/reduction path.')
        self.problem._check_parent(state.current.coupled)

    def trial_gravity(self,load_factor,parent):
        self._check(parent)
        if isinstance(load_factor,(bool,np.bool_)) or not np.isscalar(load_factor) or not np.isfinite(load_factor) or not 0<load_factor<=1:
            raise ValueError('Gravity ramp factor must be in (0,1].')
        if any(f.kind=='strength' for f in parent.frames) or load_factor<=parent.current.coupled.factor:
            raise ValueError('Gravity ramp must increase before strength reduction.')
        return self._trial('gravity',parent.current.strength_factor,float(load_factor),parent)

    def trial_strength(self,strength_factor,parent):
        self._check(parent);strength_factor=_positive(strength_factor)
        if parent.current.coupled.factor!=1.:raise ValueError('Complete gravity ramp before reducing strength.')
        if strength_factor<=parent.current.strength_factor:raise ValueError('Strength factor must increase along the accepted weakening branch.')
        return self._trial('strength',strength_factor,1.,parent)

    def _trial(self,kind,strength_factor,load_factor,parent):
        before=parent.fingerprint()
        with self._strength(strength_factor) as p:
            fixed=p.trial(load_factor,parent.current.coupled)
            accepted=p.commit(parent.current.coupled,fixed)
        candidate=SRMState(self.signature,parent.frames+(SRMFrame(strength_factor,kind,accepted),))
        if parent.fingerprint()!=before:raise RuntimeError('SRM trial changed its accepted parent.')
        report=dict(converged=True,kind=kind,strength_factor=strength_factor,gravity_load_factor=load_factor,
                    physical_checks=fixed.report,parent_preserved=True,classification='ACCEPTED_EQUILIBRIUM; Fs not established')
        return SRMTrial(candidate,before,report)

    def commit(self,parent,trial):
        self._check(parent)
        if parent.fingerprint()!=trial.parent_fingerprint or not trial.report.get('converged'):
            raise ValueError('Stale or failed SRM trial.')
        self._check(trial.candidate)
        if len(trial.candidate.frames)!=len(parent.frames)+1 or SRMState(self.signature,trial.candidate.frames[:-1]).fingerprint()!=parent.fingerprint():
            raise ValueError('SRM trial has a different accepted path.')
        return trial.candidate

    def restore(self,data):
        if data.get('version')!=1 or data.get('signature')!=self.signature:raise ValueError('SRM checkpoint family mismatch.')
        frames=[]
        for raw in data['frames']:
            q=raw['coupled'];coupled=CoupledState(q['signature'],q['boundary_unknown'],tuple(PlasticState.from_dict(s) for s in q['plastic_states']),tuple(q['factors']))
            if q.get('version')!=1 or coupled.fingerprint()!=q.get('fingerprint'):raise ValueError('SRM coupled frame checksum mismatch.')
            frames.append(SRMFrame(raw['strength_factor'],raw['kind'],coupled))
        restored=SRMState(self.signature,tuple(frames))
        if restored.fingerprint()!=data.get('fingerprint'):raise ValueError('SRM checkpoint checksum mismatch.')
        if frames[0].kind!='initial' or frames[0].strength_factor!=self.initial_strength_factor or frames[0].coupled.fingerprint()!=self.problem.initial_state().fingerprint():
            raise ValueError('SRM initial state mismatch.')
        strength_started=False
        for j,f in enumerate(frames[1:],1):
            previous=frames[j-1]
            if f.kind=='gravity':
                if strength_started or f.strength_factor!=previous.strength_factor or not previous.coupled.factor<f.coupled.factor<=1:
                    raise ValueError('Invalid SRM gravity history.')
            elif f.kind=='strength':
                strength_started=True
                if previous.coupled.factor!=1 or f.coupled.factor!=1 or f.strength_factor<=previous.strength_factor:raise ValueError('Invalid SRM weakening history.')
            else:raise ValueError('Repeated SRM initial frame.')
            if f.coupled.factors[:-1]!=previous.coupled.factors:raise ValueError('SRM load path mismatch.')
            with self._strength(f.strength_factor) as p:p.restore(f.coupled.to_dict())
        self._check(restored);return restored

    def advance(self,kind,factor,parent):
        """Return (accepted state, report); failure never creates an Fs bracket."""
        self._check(parent);before=parent.fingerprint()
        try:
            trial=self.trial_gravity(factor,parent) if kind=='gravity' else self.trial_strength(factor,parent) if kind=='strength' else None
            if trial is None:raise ValueError('Unknown SRM advance kind.')
            return self.commit(parent,trial),trial.report
        except NonlinearError as exc:
            if parent.fingerprint()!=before:raise RuntimeError('Failed SRM trial changed accepted history.') from exc
            return parent,dict(converged=False,classification='UNDETERMINED; not collapse',error_code=exc.code,
                               requested_kind=kind,requested_factor=float(factor),last_accepted_strength_factor=parent.current.strength_factor,
                               last_accepted_gravity_load_factor=parent.current.coupled.factor,parent_preserved=True,detail=exc.report)
