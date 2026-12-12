"""Quasi-static small-strain Biot consolidation on rectangular subregions.

Each control volume has its own elastic BEM boundary. Pore pressure is
cellwise constant. The mechanical effect is an effective traction offset
alpha*p*n on every face, and volume change is the boundary flux of u.
Total interface tractions balance even for discontinuous alpha or pressure.
"""
import math
import numpy as np
from scipy.linalg import solve

from .model import BoundaryActions, build
from .precision import json_safe
from .slip_surface_dd.geometry import polygon_region


def _grid(width, columns, layers):
    if (not np.isscalar(width) or not np.isfinite(width) or width <= 0
            or type(columns) is not int or columns < 1 or not layers):
        raise ValueError("Positive width, integer column count and layers required")
    rows = []
    for layer in layers:
        n = layer["cells"]
        keys = {"E", "nu", "thickness", "k", "alpha", "inverse_M", "cells"}
        if (set(layer)-keys or type(n) is not int or n < 1 or (len(rows)+n)*columns > 100
                or any(isinstance(v, bool) or not isinstance(v, (int, float))
                       or not math.isfinite(v) for v in layer.values())):
            raise ValueError("Finite layer data and at most 100 hydraulic cells required")
        if (min(layer["E"], layer["thickness"], layer["k"]) <= 0
                or not -1 < layer["nu"] < .5 or not 0 < layer.get("alpha", 1.) <= 1
                or layer.get("inverse_M", 0.) < 0):
            raise ValueError("Check elasticity, thickness, conductivity and Biot parameters")
        rows += [dict(E=layer["E"], nu=layer["nu"], dz=layer["thickness"]/n,
                      alpha=layer.get("alpha", 1.), invM=layer.get("inverse_M", 0.),
                      k=layer["k"])]*n
    return width/columns, rows


def _domain(dx, nx, rows):
    regions, bonds, groups = [], [], []
    roller_x = (["u", "t"], [0., 0.])
    roller_y = (["t", "u"], [0., 0.])
    free = (["t", "t"], [0., 0.])
    y = 0.
    for j, row in enumerate(rows):
        low = y-row["dz"]
        for i in range(nx):
            x = i*dx
            polygon = [[x, low], [x+dx, low], [x+dx, y], [x, y]]
            bc = [roller_y if j == len(rows)-1 else None,
                  roller_x if i == nx-1 else None, free if j == 0 else None,
                  roller_x if i == 0 else None]
            k = len(regions)
            r, g = polygon_region(f"cell_{k}", polygon, bc, dict(E=row["E"], nu=row["nu"]),
                                  max(dx, row["dz"])*2)
            for neighbour, a, b in ((k-1, 1, 3), (k-nx, 0, 2)):
                if (a == 1 and i) or (a == 0 and j):
                    bonds.append(dict(region_a=regions[neighbour]["name"], elements_a=groups[neighbour][a],
                                      region_b=r["name"], elements_b=g[b]))
            regions.append(r)
            groups.append(g)
        y = low
    return dict(dimension=2, state="plane_strain", regions=regions, interfaces=bonds,
                solver=dict(backend="dense"), equilibrium_compatibility=True)


def _mechanics(dx, nx, rows, alpha):
    """One factorization for unit face loads and unit excess pressures."""
    model = _domain(dx, nx, rows)
    system = BoundaryActions(*build(model))
    regions = system.regions
    n, dof = len(regions), system.n
    A = np.zeros((dof, dof))
    # Materialize only nonzero local blocks of the shared bonded operator.
    for kind, nodes, col, scale in system.groups:
        for side, (k, i) in enumerate(nodes):
            reg = regions[k]
            op = reg["op"]
            block = slice(system.offsets[k], system.offsets[k+1])
            local = slice(2*i, 2*i+2)
            H, G = op.Hmatrix[:, local], op.Gmatrix[:, local]
            if kind == "external":
                A[block, col:col+2] = np.where(reg["mask"][i], -scale*G, H)
            else:
                A[block, col:col+2] = H
                A[block, col+2:col+4] = (1 if side else -1)*scale*G
    rhs = np.zeros((dof, n+nx))
    for k, reg in enumerate(regions):
        mesh, op = reg["mesh"], reg["op"]
        block = slice(system.offsets[k], system.offsets[k+1])
        rhs[block, k] = op.Gmatrix @ (alpha[k]*mesh.normal.ravel())
        if k < nx:
            # Top is side 2 and each side has three discontinuous field nodes.
            rhs[block, n+k] = -op.Gmatrix[:, 13:18:2].sum(axis=1)
    Z = solve(A, rhs)
    residual = np.linalg.norm(A @ Z-rhs, axis=0)/np.maximum(np.linalg.norm(rhs, axis=0), 1e-30)
    if np.max(residual) > 1e-8:
        raise ArithmeticError("BEM unit responses did not converge")
    volumes = np.zeros((n, n+nx))
    settlement = np.zeros((nx, n+nx))
    stress = np.zeros((n, 3, n+nx))
    w = np.array([3/8, 1/4, 3/8])
    raw = []
    for col in range(n+nx):
        u, traction = system.decode(Z[:, col])
        if col < n:
            traction[col] += alpha[col]*regions[col]["mesh"].normal
        else:
            traction[col-n][6:9, 1] -= 1.
        if np.linalg.norm(system.apply(u, traction)) > 1.e-8*np.linalg.norm(rhs[:, col]):
            raise ArithmeticError("Bonded BEM response reconstruction mismatch")
        defects = []
        for reg, v, t in zip(regions, u, traction):
            info = reg["equilibrium"]
            defects.extend(info["rawH"] @ v.ravel()-info["rawG"] @ t.ravel())
        raw.append(float(np.linalg.norm(defects)/max(np.linalg.norm(rhs[:, col]), 1.e-30)))
        for k, reg in enumerate(regions):
            mesh, mat = reg["mesh"], reg["mat"]
            # The divergence theorem gives the mean displacement gradient.
            mass = np.kron(mesh.element_length, w)
            area = dx*rows[k//nx]["dz"]
            grad = (u[k].T*mass) @ mesh.normal/area
            volumes[k, col] = np.trace(grad)*area
            strain = (grad+grad.T)/2
            sigma = mat.E/(1+mat.nu)*(strain+np.eye(2)*np.trace(strain)*mat.nu/(1-2*mat.nu))
            stress[k, :, col] = [-sigma[0, 0], -sigma[1, 1], sigma[0, 1]]
            if k < nx:
                settlement[k, col] = -w @ u[k][6:9, 1]
    return volumes, settlement, stress, dict(boundary_dof=dof, unit_residual_max=float(np.max(residual)),
                                         raw_collocation_unit_max=max(raw))

def _hydraulics(dx, nx, rows, gamma_w, drained):
    """Two-point fluxes in pressure units, harmonic resistance at interfaces."""
    n = nx*len(rows)
    matrix = np.zeros((n, n))
    faces = {side: np.zeros(n) for side in ("top", "bottom", "left", "right")}
    if not isinstance(drained, list) or set(drained)-set(faces) or len(set(drained)) != len(drained):
        raise ValueError("Drainage boundaries must be unique top/bottom/left/right names")
    for j, row in enumerate(rows):
        for i in range(nx):
            a = j*nx+i
            dz, k = row["dz"], row["k"]
            for side, other, length, resistance in [
                    ("right", a+1 if i+1<nx else None, dz, dx/k),
                    ("bottom", a+nx if j+1<len(rows) else None, dx,
                     .5*(dz/k+rows[min(j+1, len(rows)-1)]["dz"]/rows[min(j+1, len(rows)-1)]["k"]))]:
                if other is not None:
                    indices = [a, other]
                    matrix[np.ix_(indices, indices)] += length/(gamma_w*resistance)*np.array([[1., -1.], [-1., 1.]])
            if j == 0:
                faces["top"][a] = 2*k*dx/(gamma_w*dz)
            if j == len(rows)-1:
                faces["bottom"][a] = 2*k*dx/(gamma_w*dz)
            if i == 0:
                faces["left"][a] = 2*k*dz/(gamma_w*dx)
            if i == nx-1:
                faces["right"][a] = 2*k*dz/(gamma_w*dx)
    outlets = {side: faces[side] for side in drained}
    for v in outlets.values():
        matrix += np.diag(v)
    return matrix, outlets


def consolidate(width, columns, layers, history, drained=None, gamma_w=9.81):
    """Implicit coupled solution for piecewise-constant pressure and surface loading.

    Start at t=0 with a drained, unloaded reference. Step 0 applies an
    instantaneous undrained load. Later pressures and loads are endpoint
    values on each backward Euler interval. No-flow boundaries are natural.
    """
    dx, rows = _grid(width, columns, layers)
    nx = columns
    n = nx*len(rows)
    if not isinstance(history, list) or not 1 <= len(history) <= 20000 or not np.isfinite(gamma_w) or gamma_w <= 0:
        raise ValueError("Finite positive gamma_w and 1..20000 history steps required")
    alpha = np.repeat([r["alpha"] for r in rows], nx)
    fluid = np.repeat([dx*r["dz"]*r["invM"] for r in rows], nx)
    K, faces = _hydraulics(dx, nx, rows, gamma_w, ["top"] if drained is None else drained)
    D, W, stress, info = _mechanics(dx, nx, rows, alpha)
    S = np.diag(fluid)+alpha[:, None]*D[:, :n]
    coupling = alpha[:, None]*D[:, n:]
    info["storage_reciprocity_defect"] = np.linalg.norm(S-S.T)/np.linalg.norm(S)
    if np.linalg.eigvalsh((S+S.T)/2).min() <= 0:
        raise ArithmeticError("Unstable coupled storage matrix")
    p, q, content = np.zeros(n), np.zeros(nx), np.zeros(n)
    levels = {key: 0. for key in faces}
    steps = []
    time, total = 0., 0.
    dz = np.array([r["dz"] for r in rows])
    depths = dz.cumsum()-.5*dz
    for index, item in enumerate(history):
        end = item["time_s"]
        if (not np.isfinite(end) or (end != 0 if index == 0 else end <= time)
                or set(item)-{"time_s", "load_kPa", "boundary_excess_kPa"}):
            raise ValueError("History starts at zero with strictly increasing endpoint times")
        dt = end-time
        load = np.asarray(item.get("load_kPa", q), float)
        if load.ndim == 0:
            load = np.full(nx, float(load))
        if load.shape != (nx,) or not np.isfinite(load).all():
            raise ValueError("One finite surface pressure per column or a uniform scalar required")
        for side, value in item.get("boundary_excess_kPa", {}).items():
            if side not in levels or not np.isfinite(value):
                raise ValueError("Finite excess pressure on a drained boundary required")
            levels[side] = float(value)
        source = sum((faces[k]*v for k, v in levels.items()), np.zeros(n))
        rhs = S @ p-coupling @ (load-q)+dt*source
        next_p = solve(S+dt*K, rhs)
        x = np.r_[next_p, load]
        volume = D @ x
        new_content = alpha*volume+fluid*next_p
        drains = {k: dt*float(v @ (next_p-levels[k])) for k, v in faces.items()}
        balance = new_content-content+dt*(K @ next_p-source)
        reference = max(np.max(np.abs(alpha*volume)), np.max(np.abs(rhs)), 1e-12)
        if not np.isfinite(balance).all() or np.max(abs(balance)) > 1e-7*reference+1e-13:
            raise ArithmeticError("Local coupled water balance failed")
        total += sum(drains.values())
        state = np.einsum("ijk,k->ij", stress, x)
        head = next_p.reshape(-1, nx)/gamma_w
        gx = np.diff(head, axis=1)/dx
        gz = np.diff(head, axis=0)/np.diff(depths)[:, None]
        steps.append(dict(time_s=end, load_kPa=load, surface_settlement_m=W @ x,
                          interior_gradient_x=gx, interior_gradient_down=gz,
                          excess_kPa=next_p, effective_xx_yy_xy_kPa=state, volume_change_m2=volume,
                          boundary_excess_kPa=dict(levels), outflow_step_m2=drains,
                          accumulated_outflow_m2=total, storage_change_m2=sum(new_content),
                          cumulative_balance_error_m2=total+sum(new_content),
                          max_local_balance_error_m2=np.max(abs(balance))))
        time, p, q, content = end, next_p, load, new_content
    return json_safe(dict(method="plane-strain subregion BEM + cell-centred Biot flow",
                          layout="row-major from surface down, left to right",
                          x_m=dx*(np.arange(nx)+.5), depth_m=depths,
                          diagnostics=info, steps=steps))
