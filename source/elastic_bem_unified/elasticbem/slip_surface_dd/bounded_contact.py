"""Bounded disjunctive candidate search for fixed-factor dry Coulomb contact.

Bounds limit the search, not the physical contact law. Infeasibility, a time
limit or a rejected candidate is never a collapse certificate. Every returned
candidate must still pass OpeningInterface.finish and the force audit.
"""
import numpy as np
from scipy.optimize import Bounds,LinearConstraint,milp
from scipy.sparse import coo_matrix


def candidate(opening,law,previous_slip,previous_gap,lam,*,jump_bound=.001,traction_bound=.1,time_limit=30):
    if opening.gc is not None:raise ValueError('Bounded contact search does not support cohesive softening.')
    if not np.isfinite([lam,jump_bound,traction_bound,time_limit]).all() or min(lam,jump_bound,traction_bound,time_limit)<=0:
        raise ValueError('Positive finite factor, search bounds and time limit required.')
    c=opening.c;n=c.count;N=9*n;E,L=c.stress_scale,c.length_scale
    if n>512:return None,dict(status='SEARCH_DIMENSION_LIMIT',collapse_proven=False)
    previous_slip=np.asarray(previous_slip,float);previous_gap=np.asarray(previous_gap,float)
    if previous_slip.shape!=(n,) or previous_gap.shape!=(n,) or not np.isfinite([previous_slip,previous_gap]).all() or np.any(previous_gap< -1e-10*L):
        raise ValueError('Finite matching history and nonnegative previous gap required.')
    S,Sg=c.shear_response*L/E,opening.Sg*L/E
    P,Pg=c.pressure_response*L/E,opening.Pg*L/E
    shear=(opening.s0+c.shear_response@previous_slip+opening.Sg@previous_gap)/E
    compression=(opening.p0+c.pressure_response@previous_slip+opening.Pg@previous_gap)/E
    mu=lam*np.broadcast_to(law.friction,(n,))
    cohesion=lam*np.broadcast_to(law.cohesion,(n,))*~opening.debonded*opening.cfac/E
    D,T=jump_bound,traction_bound
    gap0=previous_gap/L
    row_ids=[];column_ids=[];coefficients=[];lower=[];upper=[]
    def row(values,lo=-np.inf,hi=np.inf):
        row_id=len(lower)
        for index,value in values.items():
            if value!=0:row_ids.append(row_id);column_ids.append(index);coefficients.append(value)
        lower.append(lo);upper.append(hi)
    for i in range(n):
        values={2*n+i:1};values.update({j:-S[i,j] for j in range(n)});values.update({n+j:-Sg[i,j] for j in range(n)})
        row(values,shear[i],shear[i])
        values={3*n+i:1};values.update({j:-P[i,j] for j in range(n)});values.update({n+j:-Pg[i,j] for j in range(n)})
        row(values,compression[i],compression[i])
        # States: open, closed-stick, closed-positive-slip, closed-negative-slip.
        z=[5*n+4*i+k for k in range(4)]
        row({k:1 for k in z},1,1)
        row({i:1,4*n+i:-1},hi=0);row({i:-1,4*n+i:-1},hi=0)
        row({n+i:1,z[0]:-D},hi=-gap0[i])
        row({i:1,z[0]:-D,z[2]:-D},hi=0);row({i:-1,z[0]:-D,z[3]:-D},hi=0)
        row({3*n+i:1,z[0]:T},hi=T)
        row({2*n+i:1,z[0]:T},hi=T);row({2*n+i:-1,z[0]:T},hi=T)
        row({2*n+i:1,3*n+i:-mu[i]},hi=cohesion[i]);row({2*n+i:-1,3*n+i:-mu[i]},hi=cohesion[i])
        M=(1+mu[i])*T+cohesion[i]
        for zi,sign in [(z[2],1),(z[3],-1)]:
            row({2*n+i:1,3*n+i:sign*mu[i],zi:M},hi=M-sign*cohesion[i])
            row({2*n+i:-1,3*n+i:-sign*mu[i],zi:M},hi=M+sign*cohesion[i])
    objective=np.r_[np.zeros(n),np.ones(n),np.zeros(2*n),np.ones(n),np.zeros(4*n)]
    lb=np.r_[np.full(n,-D),-gap0,np.full(n,-T),np.zeros(2*n),np.zeros(4*n)]
    ub=np.r_[np.full(n,D),D-gap0,np.full(2*n,T),np.full(n,D),np.ones(4*n)]
    for i in range(n):
        if opening.always_closed or (opening.event_mode and not opening.debonded[i]):ub[5*n+4*i]=0
        if opening.force_open[i]:lb[5*n+4*i]=1
    if np.any(lb>ub):return None,dict(status='HISTORY_EXCEEDS_SEARCH_BOUND',collapse_proven=False)
    result=milp(objective,integrality=np.r_[np.zeros(5*n),np.ones(4*n)],bounds=Bounds(lb,ub),
                constraints=LinearConstraint(coo_matrix((coefficients,(row_ids,column_ids)),shape=(len(lower),N)).tocsc(),lower,upper),options={'time_limit':time_limit,'mip_rel_gap':1e-9})
    info=dict(status=int(result.status),message=result.message,jump_bound_m=D*L,traction_bound_kPa=T*E,
              collapse_proven=False,candidate_requires_independent_audit=True)
    return (None if result.x is None or not np.isfinite(result.x).all() else result.x[:2*n]),info
