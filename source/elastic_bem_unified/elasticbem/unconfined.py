"""Dupuit-Boussinesq flow over a flat base, positive saturated thickness only."""
import math
import numpy as np
from scipy.linalg import solve_banded
from .precision import json_safe


def _finite(v, name):
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        raise ValueError(f"Finite {name} is required")
    return float(v)


def _advance(h0, dx, left, right, recharge, dt, sy, k):
    # q = -k/2 * d(h^2)/dx. Boundary gauges lie half a cell from each centre.
    n = len(h0)
    conductance = np.full(n+1, k/dx)
    conductance[[0, -1]] *= 2
    h = h0.copy()
    for count in range(1, 81):
        q = -.5*conductance*np.diff(np.r_[left, h, right]**2)
        storage = sy*dx*(h-h0)
        r = storage+dt*(np.diff(q)-recharge*dx)
        scale = max(np.max(abs(storage)), np.max(abs(h))*sy*dx, 1.e-12)
        roundoff = np.finfo(float).eps*dt*np.max(conductance)*max(left, right, max(h))**2
        if max(abs(r)) <= 1.e-11*scale+20*roundoff:
            return h, q, r, count
        # The two internal diagonals differentiate the neighbour head.
        band = np.zeros((3, n))
        band[0, 1:] = -dt*conductance[1:n]*h[1:]
        band[1] = sy*dx+dt*(conductance[:-1]+conductance[1:])*h
        band[2, :-1] = -dt*conductance[1:n]*h[:-1]
        change = solve_banded((1, 1), band, -r)
        falling = change < 0
        fraction = min(1., np.min(-.95*h[falling]/change[falling], initial=1.))
        h += fraction*change
        if not np.isfinite(h).all() or min(h) <= 0:
            raise ArithmeticError("Invalid thickness in free-surface iteration")
    raise ArithmeticError("Free-surface iteration did not converge")


def unconfined(length, cells, k, specific_yield, history, initial=None):
    """Implicit conservative flow. The initial profile defaults to steady h²."""
    length = _finite(length, "length")
    k = _finite(k, "conductivity")
    sy = _finite(specific_yield, "specific_yield")
    if length <= 0 or k <= 0 or not 0 < sy <= 1 or type(cells) is not int or not 2 <= cells <= 10000:
        raise ValueError("Positive length, conductivity, specific yield and 2..10000 cells required")
    if not isinstance(history, list) or not history or cells*len(history) > 2_000_000:
        raise ValueError("Provide history within the two-million cell-step budget")
    dx = length/cells
    x = (np.arange(cells)+.5)*dx
    steps = []
    state = dict(left_m=None, right_m=None, recharge_m_s=0.)
    time = 0.
    for index, item in enumerate(history):
        if not isinstance(item, dict) or set(item)-set(state)-{"time_s"}:
            raise ValueError("Invalid time history record")
        for key in state:
            if key in item:
                state[key] = _finite(item[key], key)
        if state["left_m"] is None or state["right_m"] is None:
            raise ValueError("Initial record requires both end heads")
        left, right, recharge = state["left_m"], state["right_m"], state["recharge_m_s"]
        t = _finite(item.get("time_s"), "time_s")
        if min(left, right) <= 0 or recharge < 0 or (t <= time if index else t != 0):
            raise ValueError("Invalid heads, recharge or times")
        if index == 0:
            if initial is None:
                h = np.sqrt(left**2+(right**2-left**2)*x/length+recharge/k*x*(length-x))
            else:
                h = np.asarray(initial, float)
            if h.shape != (cells,) or not np.isfinite(h).all() or min(h) <= 0:
                raise ValueError("Initial head must be a positive finite cell array")
        h, q, r, count = _advance(h, dx, left, right, recharge, t-time, sy, k)
        gradient = np.diff(np.r_[left, h, right])/dx
        gradient[[0, -1]] *= 2
        steps.append(dict(time_s=t, head_m=h, face_discharge_m2_s=q, gradient=gradient,
                          balance_error_m2=float(max(abs(r))), global_balance_error_m2=sum(r),
                          iterations=count, **state))
        time = t
    return json_safe(dict(method="implicit conservative Dupuit-Boussinesq",
                          assumptions="flat base, positive thickness, specified end heads",
                          x_m=x, steps=steps))
