"""Add saved/solved plastic sources to ordinary region field evaluation."""
import warnings
import numpy as np
from .plastic_integrals import source_fields,source_displacement


def augment(points,mat,u,stress,reports,sources,policy):
    d=mat.dimension;ns=d*d+(1 if d==2 else 0)
    target=np.r_[np.full(d,policy.displacement_tol),np.full(ns,policy.stress_tol)]
    u_budget=policy.displacement_tol/(2*len(sources));s_budget=policy.stress_tol/(2*len(sources))
    for i,x in enumerate(points):
        report=reports[i];report['tolerance']=target.tolist()
        if not report['value_available']:continue
        ambiguous=any(min(cell.mesh.recentered().closest(e,x-cell.vertices[0])[1] for e in range(cell.mesh.ne))<=cell.scale*1e-10 for cell,P in sources)
        details=[];error=np.array(report['error_estimate'],float)
        try:
            for cell,P in sources:
                maximum=int(policy.max_points)*cell.mesh.ne
                if ambiguous:
                    value,checks=source_displacement([x],cell,P,mat,rtol=np.finfo(float).tiny,atol=u_budget,max_points=maximum)
                    u[i]+=value[0];error[:d]+=max(checks[0]['last_change_m'],64*np.finfo(float).eps*np.linalg.norm(value[0]))
                    details.extend(checks)
                else:
                    value=source_fields([x],cell,P,mat,rtol=np.finfo(float).tiny,u_atol=u_budget,stress_atol=s_budget,max_points=maximum)
                    u[i]+=value.displacement[0];stress[i]+=value.stress[0];checks=value.reports
                    error[:d]+=max(checks[0]['last_displacement_change_m'],64*np.finfo(float).eps*np.linalg.norm(value.displacement[0]))
                    error[d:]+=max(checks[0]['last_stress_change_kPa'],64*np.finfo(float).eps*np.linalg.norm(value.stress[0]))
                    details.extend(checks)
        except RuntimeError as exc:
            u[i]=np.nan;stress[i]=np.nan
            report.update(converged=False,value_available=False,error_code='PLASTIC_SOURCE_QUADRATURE_UNMET',plastic_error=str(exc))
        else:
            report.update(plastic_source_reports=details,error_estimate=error.tolist())
            if ambiguous:
                stress[i]=np.nan
                report.update(converged=False,value_available=False,displacement_available=True,error_code='AMBIGUOUS_SUPPORT_FACE')
            elif not np.all(error<=target):
                report.update(converged=False,error_code='PLASTIC_SOURCE_TOLERANCE_UNMET')
            report['error_scope']+='; plastic source quadrature included, support discretization/off-center yield excluded'
        if not report['converged']:warnings.warn(report['error_code']+': select a side or refine the requested source quadrature.',RuntimeWarning)
    return u,stress,reports
