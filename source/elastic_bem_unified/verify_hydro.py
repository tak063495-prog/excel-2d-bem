"""Reproducible analytical checks for the Python hydro-mechanical work."""
import json
from pathlib import Path
import platform
import subprocess
import sys
import time

import numpy as np
import scipy
from threadpoolctl import threadpool_limits

from elasticbem import Mesh
from elasticbem.hydro_bem import FixedStressBEM
from elasticbem.plastic_support import SupportCell
from elasticbem.poroelastic import (
    FluidHistoryCell, LinearBiotStep, LoadControlledPlate, OneWayElasticity, PressureCell,
    backward_euler_seepage,
)
from elasticbem.seepage import AffineFluidField, HydraulicInterface, HydraulicRegion, _RegionOperator, solve_seepage
from generate_examples import box_mesh, region, two_material_model


def peak_kib():
    if sys.platform == "win32":
        import psutil

        return psutil.Process().memory_info().peak_wset / 1024
    import resource

    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / 1024 if sys.platform == "darwin" else rss


def constant(value):
    return lambda x: np.full(len(x), value)


def box(dimension, resolution, lower=0., upper=1.):
    lo = [lower] + [0.] * (dimension - 1)
    hi = [upper] + [1.] * (dimension - 1)
    vertices, elements, _ = box_mesh(dimension, resolution, lower=lo, upper=hi)
    return Mesh(vertices, elements, dimension, 2, dict(boundary_order=24, self_order=56))


def wall(mesh, location):
    return [i for i, face in enumerate(mesh.curves) if np.allclose(face[:, 0], location)]


def insulated(mesh):
    return {e: ("flux", 0.) for e in range(mesh.ne)}


def hydraulic_errors(result, region_id, points, exact_head, exact_flux):
    h, p, j = result.evaluate(region_id, points)
    return {
        "head_absolute": float(np.max(abs(h - exact_head))),
        "pressure_absolute_kPa": float(np.max(abs(p - 9.81 * (exact_head - points[:, -1])))),
        "flux_absolute_m_s": float(np.max(abs(j - exact_flux))),
        "boundary_residual": result.residual,
        "net_boundary_flux_m3_s": max(map(abs, result.net_boundary_flux)),
        "interface_flux_defect_m3_s": max(map(abs, result.interface_flux_defect), default=0.),
    }


def steady(dimension, resolution, case, *, backend="dense"):
    a = box(dimension, resolution)
    scale = 0.02
    conditions = insulated(a)
    points = np.array([[x] + [0.5] * (dimension - 1) for x in [.25, .5, .75]])
    direction = np.eye(dimension)[0]
    if case == "layered":
        b = box(dimension, resolution, 1., 2.)
        conditions_b = insulated(b)
        for e in wall(a, 0.):
            conditions[e] = ("head", 3.)
        for e in wall(b, 2.):
            conditions_b[e] = ("head", 0.)
        pair = []
        for e in wall(a, 1.):
            f = min(wall(b, 1.), key=lambda f: np.linalg.norm(
                a.curves[e].mean(axis=0) - b.curves[f].mean(axis=0)))
            pair.append(HydraulicInterface((0, e), (1, f)))
            del conditions[e], conditions_b[f]
        result = solve_seepage([HydraulicRegion(a, scale, conditions),
                                HydraulicRegion(b, 2 * scale, conditions_b)], pair, backend=backend)
        err1 = hydraulic_errors(result, 0, points, 3 - 2 * points[:, 0], 2 * scale * direction)
        points += direction
        err2 = hydraulic_errors(result, 1, points, 2 - points[:, 0], 2 * scale * direction)
        return {k: max(err1[k], err2[k]) for k in err1}
    if case == "gradient":
        for e in wall(a, 0.) + wall(a, 1.):
            conditions[e] = ("pressure", lambda x: 9.81 * (2 - x[:, 0] - x[:, -1]))
    elif case == "neumann":
        for e in wall(a, 0.):
            conditions[e] = ("flux", -scale)
        for e in wall(a, 1.):
            conditions[e] = ("flux", scale)
        bad = conditions.copy()
        bad[wall(a, 0.)[0]] = ("flux", scale)
        try:
            solve_seepage([HydraulicRegion(a, scale, bad)], backend=backend)
        except ValueError as exc:
            if "Incompatible pure-Neumann" not in str(exc):
                raise
        else:
            raise AssertionError("Unbalanced Neumann accepted")
    result = solve_seepage([HydraulicRegion(a, scale, conditions)], gauge_head=1.5, backend=backend)
    if case == "zero":
        return hydraulic_errors(result, 0, points, 1.5, np.zeros(dimension))
    return hydraulic_errors(result, 0, points, 2 - points[:, 0], scale * direction)


def support(dimension):
    if dimension == 2:
        return SupportCell([[0, 0], [1, 0], [1, 1], [0, 1]])
    return SupportCell([[i, j, k] for i in range(2) for j in range(2) for k in range(2)])


def one_way(dimension):
    body = 20.
    alpha = .75
    vertical = np.eye(dimension)[0]
    spec, _ = region("column", dimension)
    spec["material"]["gamma"] = body
    vertices = np.asarray(spec["vertices"])
    spec["boundary_conditions"] = []
    for e, ids in enumerate(spec["elements"]):
        x = vertices[ids]
        if np.allclose(x[:, 0], 0.):
            types = ["u"] * dimension
        else:
            types = ["t"] * dimension
            for j in range(1, dimension):
                if np.allclose(x[:, j], 0.) or np.allclose(x[:, j], 1.):
                    types[j] = "u"
        spec["boundary_conditions"].append(dict(elements=[e], type=types, values=[0.] * dimension))
    model = dict(dimension=dimension, regions=[spec], gravity_direction=(-vertical).tolist(),
                 solver=dict(backend="dense"), integration=dict(boundary_order=24, self_order=64))
    mechanical = OneWayElasticity(model)
    mesh = mechanical.actions.regions[0]["mesh"]
    bc = insulated(mesh)
    for e in wall(mesh, 1.):
        bc[e] = ("pressure", 0.)
    flow = solve_seepage([HydraulicRegion(mesh, .02, bc)], vertical=vertical)
    cell = support(dimension)
    points = np.array([[x] + [.5] * (dimension - 1) for x in [.25, .5, .75]])
    fit = np.array([[x] + [.5] * (dimension - 1) for x in [.2, .8]])
    fit_h = flow.evaluate(0, fit)[1]
    coeff = np.polynomial.polynomial.polyfit(fit[:, 0] - .5, fit_h, 1)
    pressure = PressureCell(cell, {(0,) * dimension: coeff[0], (1,) + (0,) * (dimension - 1): coeff[1]})
    result = mechanical.solve([[pressure]], [alpha])
    u, total, effective, p = result.evaluate(0, points)
    material = mechanical.actions.regions[0]["mat"]
    exact_p = 9.81 * (1 - points[:, 0])
    weight = body - alpha * 9.81
    exact_u = weight * (.5 * points[:, 0]**2 - points[:, 0]) / (material.lam + 2 * material.mu)
    strain = np.zeros((len(points), dimension, dimension))
    strain[:, 0, 0] = -weight * (1 - points[:, 0]) / (material.lam + 2 * material.mu)
    exact_effective = material.stress(strain)
    exact_total = exact_effective - alpha * exact_p[:, None, None] * np.eye(3)
    return {
        "pressure_error_kPa": float(np.max(abs(p - exact_p))),
        "settlement_relative": float(np.linalg.norm(u[:, 0] - exact_u) / np.linalg.norm(exact_u)),
        "effective_stress_relative": float(np.linalg.norm(effective - exact_effective) / np.linalg.norm(exact_effective)),
        "total_stress_relative": float(np.linalg.norm(total - exact_total) / np.linalg.norm(exact_total)),
        "boundary_residual": result.boundary_residual,
        "relative_force_imbalance": result.relative_force_imbalance,
    }


def one_way_layered(dimension=2, head_drop=0., boundary_resolution=1, support_divisions=1):
    """Two bonded strata, continuous pressure and piecewise saturated weight."""
    axis = np.eye(dimension)[0]
    model = two_material_model(dimension, "plane_strain", n=boundary_resolution)
    model.update(solver=dict(backend="dense"), gravity_direction=(-axis).tolist(),
                 integration=dict(boundary_order=24, self_order=64))
    for i, item in enumerate(model["regions"]):
        item["material"]["gamma"] = 20. + 10. * i
        item["boundary_conditions"] = []
        vertices = np.asarray(item["vertices"])
        for e, ids in enumerate(item["elements"]):
            face = vertices[ids]
            if np.allclose(face[:, 0], 1.):
                continue
            if np.allclose(face[:, 0], 0.):
                kinds = ["u"] * dimension
            elif np.allclose(face[:, 0], 2.):
                kinds = ["t"] * dimension
            else:
                kinds = ["t"] * dimension
                for j in range(1, dimension):
                    if np.allclose(face[:, j], 0.) or np.allclose(face[:, j], 1.):
                        kinds[j] = "u"
            item["boundary_conditions"].append(dict(elements=[e], type=kinds, values=[0.] * dimension))
    mechanics = OneWayElasticity(model)
    regions, interfaces = [], []
    for i, item in enumerate(mechanics.actions.regions):
        mesh = item["mesh"]
        conditions = insulated(mesh)
        for e in wall(mesh, 1.):
            del conditions[e]
        if i == 0 and head_drop:
            for e in wall(mesh, 0.):
                conditions[e] = ("head", 2. + head_drop)
        if i == 1:
            for e in wall(mesh, 2.):
                conditions[e] = ("pressure", 0.)
        regions.append(HydraulicRegion(mesh, (.02, .03)[i], conditions))
    a, b = [item.mesh for item in regions]
    for e in wall(a, 1.):
        f = min(wall(b, 1.), key=lambda f: np.linalg.norm(a.curves[e].mean(axis=0) - b.curves[f].mean(axis=0)))
        interfaces.append(HydraulicInterface((0, e), (1, f)))
    flow = solve_seepage(regions, interfaces, vertical=axis)
    alpha = (.7, .8)
    discharge = head_drop / (1 / .02 + 1 / .03)
    def exact_pore(i, x):
        head = 2. + head_drop - discharge * (i / .02 + (x - i) / (.02, .03)[i])
        return 9.81 * (head - x)
    pressures = []
    for i in range(2):
        partition = []
        for j in range(support_divisions):
            vertices = support(dimension).vertices.copy()
            vertices[:, 0] = i + (j + vertices[:, 0]) / support_divisions
            cell = SupportCell(vertices)
            probes = np.array([[i + (j + z) / support_divisions] + [.5] * (dimension - 1)
                               for z in (.2, .8)])
            fit = np.polynomial.polynomial.polyfit(probes[:, 0] - cell.center[0], flow.evaluate(i, probes)[1], 1)
            partition.append(PressureCell(cell, {(0,) * dimension: fit[0],
                                                  (1,) + (0,) * (dimension - 1): fit[1]}))
        pressures.append(partition)
    response = mechanics.solve(pressures, alpha)
    u_offset, relative_stress, relative_displacement, pressure_error = 0., 0., 0., 0.
    dry_weights = [r["mat"].gamma for r in mechanics.actions.regions]
    # Independent constrained-column FEM: quadratic displacement, shared interface node.
    nodes = np.linspace(0., 2., 17)
    stiffness = np.zeros((17, 17))
    force = np.zeros(17)
    quadrature, weights = np.polynomial.legendre.leggauss(3)
    for e in range(8):
        ids = np.arange(2 * e, 2 * e + 3)
        region_index = e // 4
        mat = mechanics.actions.regions[region_index]["mat"]
        jacobian = (nodes[ids[-1]] - nodes[ids[0]]) / 2
        for t, weight in zip(quadrature, weights):
            shape = np.array([t*(t-1)/2, 1-t*t, t*(t+1)/2])
            grad = np.array([t-.5, -2*t, t+.5]) / jacobian
            pore = exact_pore(region_index, shape @ nodes[ids])
            stiffness[np.ix_(ids, ids)] += weight * jacobian * (mat.lam + 2*mat.mu) * np.outer(grad, grad)
            force[ids] += weight * jacobian * (-mat.gamma * shape + alpha[region_index] * pore * grad)
    fem = np.r_[0., np.linalg.solve(stiffness[1:, 1:], force[1:])]
    fem_error = 0.
    fem_stress_error = 0.
    for i, item in enumerate(mechanics.actions.regions):
        material = item["mat"]
        modulus = material.lam + 2 * material.mu
        z = np.array([.25, .5, .75])
        x = np.column_stack([i + z] + [np.full(len(z), .5)] * (dimension - 1))
        u, total, effective, pressure = response.evaluate(i, x)
        reference = fem[np.rint(x[:, 0] * 8).astype(int)]
        fem_error = max(fem_error, np.linalg.norm(u[:, 0] - reference) / np.linalg.norm(reference))
        p_exact = exact_pore(i, x[:, 0])
        fem_strain = np.zeros((len(z), dimension, dimension))
        for j, point in enumerate(x[:, 0]):
            element = min(int(point * 4), 7)
            ids = np.arange(2 * element, 2 * element + 3)
            natural = (point - nodes[ids[1]]) * 8
            derivative = 8 * np.array([natural - .5, -2 * natural, natural + .5])
            fem_strain[j, 0, 0] = derivative @ fem[ids]
        fem_effective = material.stress(fem_strain)
        fem_total = fem_effective - (alpha[i] * p_exact)[:, None, None] * np.eye(3)
        fem_stress_error = max(fem_stress_error, np.linalg.norm(total - fem_total) / np.linalg.norm(fem_total),
                               np.linalg.norm(effective - fem_effective) / np.linalg.norm(fem_effective))
        over = sum(dry_weights[i + 1:])
        gradient_total = material.gamma
        gradient_effective = gradient_total - alpha[i] * 9.81 * (1 + discharge / (.02, .03)[i])
        eff_offset = -over - gradient_total + alpha[i] * exact_pore(i, i)
        expected = u_offset + (eff_offset*z + gradient_effective*z*z/2) / modulus
        strain = np.zeros((len(z), dimension, dimension))
        strain[:, 0, 0] = (eff_offset + gradient_effective*z) / modulus
        effective_exact = material.stress(strain)
        total_exact = effective_exact - (alpha[i] * p_exact)[:, None, None] * np.eye(3)
        relative_stress = max(relative_stress, np.linalg.norm(total - total_exact) / np.linalg.norm(total_exact),
                              np.linalg.norm(effective - effective_exact) / np.linalg.norm(effective_exact))
        relative_displacement = max(relative_displacement, np.linalg.norm(u[:, 0] - expected) / np.linalg.norm(expected))
        pressure_error = max(pressure_error, np.max(abs(pressure - p_exact)))
        u_offset += (eff_offset + gradient_effective/2) / modulus
    return dict(fem_settlement_relative=float(fem_error), fem_stress_relative=float(fem_stress_error), stress_relative=float(relative_stress), settlement_relative=float(relative_displacement),
                pressure_error=float(pressure_error), boundary_residual=response.boundary_residual,
                relative_force_imbalance=response.relative_force_imbalance)


def transient(dimension, storage, dt):
    mesh = box(dimension, 1)
    cell = support(dimension)
    old = constant(0.3)
    conductivity = .02
    beta = storage / dt
    # p=0.3+x(1-x); head adds elevation. Exact q follows by substitution.
    exact = lambda x: .3 + x[:, 0] * (1 - x[:, 0])
    source = lambda x: beta * (exact(x) - .3) + 2 * conductivity / 9.81
    bc = {e: ("pressure", exact) for e in range(mesh.ne)}
    data = FluidHistoryCell(cell, old, constant(0.), source)
    result = backward_euler_seepage([HydraulicRegion(mesh, conductivity, bc)], (),
                                    [[data]], [storage], [0.], dt)
    points = np.array([[x] + [.5] * (dimension - 1) for x in [.2, .5, .7]])
    flux = -conductivity * (np.eye(dimension)[-1] +
                           ((1 - 2 * points[:, 0]) / 9.81)[:, None] * np.eye(dimension)[0])
    checks = hydraulic_errors(result, 0, points, exact(points) / 9.81 + points[:, -1], flux)
    checks["boundary_flux_error_m3_s"] = abs(result.net_boundary_flux[0] - 2 * conductivity / 9.81)
    # The exact volume integral of q - S*(p_new-p_old)/dt is 2k/gamma.
    checks["relative_mass_error"] = checks["boundary_flux_error_m3_s"] / (2 * conductivity / 9.81)
    return checks


def drained_diffusion(resolution, dt):
    """Single-drain cosine mode with an independent BE amplitude and flux."""
    mesh = box(2, resolution)
    conductivity, storage = .02, .001
    wavenumber = np.pi / 2
    bc = insulated(mesh)
    for panel in wall(mesh, 1.):
        bc[panel] = ("pressure", 0.)
    old = lambda x: 9.81 * (1 - x[:, 0]) + np.cos(wavenumber * x[:, 0])
    hist = FluidHistoryCell(support(2), old, constant(0.), constant(0.))
    solution = backward_euler_seepage([HydraulicRegion(mesh, conductivity, bc)], (),
                                      [[hist]], [storage], [0.], dt, vertical=[1., 0.])
    points = np.column_stack([np.linspace(.03, .97, 15), np.full(15, .5)])
    computed = solution.evaluate(0, points)[1] - 9.81 * (1 - points[:, 0])
    rate = conductivity * wavenumber**2 / (9.81 * storage)
    amplitude = 1 / (1 + dt * rate)
    expected = amplitude * np.cos(wavenumber * points[:, 0])
    drainage = storage * (1 - amplitude) / wavenumber
    return dict(pressure_relative=float(np.linalg.norm(computed - expected) / np.linalg.norm(expected)),
                drainage_relative=float(abs(dt * solution.net_boundary_flux[0] - drainage) / drainage))


def temporal_order():
    """Uniform time-varying head with impermeable walls and known production."""
    mesh = box(2, 1)
    cell = support(2)
    storage, k, end = .003, .02, .8
    flow_region = HydraulicRegion(mesh, k, insulated(mesh))
    errors = []
    for steps in (4, 8, 16):
        dt = end / steps
        h = 1.
        max_ledger = 0.
        for n in range(1, steps + 1):
            now = n * dt
            prior = h
            source = storage * 9.81 * np.exp(now)
            history = FluidHistoryCell(cell, lambda x: 9.81 * (prior - x[:, -1]),
                                       constant(0.), constant(source))
            solution = backward_euler_seepage([flow_region], (), [[history]], [storage], [0.], dt)
            h = solution.evaluate(0, [[.5, .5]])[0][0]
            ledger = storage * 9.81 * (h - prior) + dt * (solution.net_boundary_flux[0] - source)
            max_ledger = max(max_ledger, abs(ledger) / (2 * dt * source))
        errors.append(float(abs(h - np.exp(end))))
    orders = np.log2(np.array(errors[:-1]) / errors[1:])
    return {"head_errors": errors, "observed_orders": orders.tolist(),
            "order_defect": float(np.max(abs(orders - 1))),
            "relative_mass": float(max_ledger)}


def axial_convolution():
    from scipy.integrate import quad
    from scipy.interpolate import CubicSpline
    from elasticbem.axial_diffusion import AxialHeadHistory, AxialParticular
    knots = np.array([0., .15, .47, 1.])
    spline = CubicSpline(knots, [1., -.2, .4, .9])
    axis = np.array([.6, .8])
    origin = np.array([2., -3.])
    history = AxialHeadHistory(axis, origin, spline)
    sample = np.array([-.2, 0., .04, .15, .81, 1., 1.2])
    points = origin + sample[:, None] * axis
    largest_value, largest_gradient = 0., 0.
    def extended(y):
        if y < 0 or y > 1:
            endpoint = float(y > 1)
            return spline(endpoint) + (y-endpoint) * spline(endpoint, 1)
        return spline(y)
    for lam in (.2, 2., 15.):
        value, grad = AxialParticular(history, 1., lam**2)(points)
        for j, x in enumerate(sample):
            bounds = [-np.inf, *sorted(set([*knots, x])), np.inf]
            def kernel(y):
                return .5 * lam * np.exp(-lam * abs(x-y)) * extended(y)
            head = sum(quad(kernel, a, b, epsabs=1e-12)[0] for a,b in zip(bounds,bounds[1:]))
            derivative = sum(quad(lambda y: -lam*np.sign(x-y)*kernel(y), a, b,
                                  epsabs=1e-12)[0] for a,b in zip(bounds,bounds[1:]))
            largest_value = max(largest_value, abs(head-value[j]))
            largest_gradient = max(largest_gradient, np.max(abs(grad[j]-derivative*axis)))
    return dict(value_absolute=float(largest_value), gradient_absolute=float(largest_gradient))


def affine_particular_step(dimension):
    mesh = box(dimension, 1)
    vertical = np.eye(dimension)[0]
    p = AffineFluidField(np.full(dimension, .5), .8, np.linspace(.2, .5, dimension))
    strain = AffineFluidField(p.center, 0., np.zeros(dimension))
    k, storage, dt = .02, .001, .1
    exact_flux = -k * (p.gradient / 9.81 + vertical)
    bc = {}
    for e in range(mesh.ne):
        normal = mesh.normal[e * mesh.nfield]
        bc[e] = ("pressure", p) if normal[0] < -.5 else ("flux", normal @ exact_flux)
    region = HydraulicRegion(mesh, k, bc)
    cell = support(dimension)
    fast = backward_euler_seepage([region], (), [[FluidHistoryCell(cell, p, strain, 0.)]],
                                  [storage], [.8], dt, vertical=vertical)
    check = backward_euler_seepage([region], (), [[FluidHistoryCell(cell, lambda x: p(x), strain, constant(0.))]],
                                   [storage], [.8], dt, vertical=vertical)
    points = np.array([[.23, .61, .42][:dimension], [.58, .4, .68][:dimension]])
    _, actual, flux = fast.evaluate(0, points)
    reference = check.evaluate(0, points)[1]
    return dict(pressure_absolute=float(max(abs(actual - p(points)))),
                flux_absolute=float(np.max(abs(flux - exact_flux))),
                radial_pressure_difference=float(max(abs(reference - actual))),
                net_flux=float(abs(fast.net_boundary_flux[0])))


def affine_radial_response(storage_rate):
    field = AffineFluidField(np.full(3, .5), .7, [.2, -.4, .3])
    op = _RegionOperator(HydraulicRegion(box(3, 1), 1., {}, storage_rate))
    sample = np.array([[.21, .36, .47], [.7, .63, .52], [1.1, .5, .5]])
    errors = []
    for gradient in (False, True):
        direct = op.source_action(sample, [(support(3), lambda x: field(x))], gradient)
        analytic = op.source_action(sample, [(support(3), field)], gradient)
        errors.append(float(np.linalg.norm(analytic - direct) / np.linalg.norm(direct)))
    return dict(value_relative=errors[0], gradient_relative=errors[1])


def transient_volume_oracle(dimension, shift):
    """Compare radial support integration to independent tensor volume quadrature."""
    from scipy.special import roots_legendre, k0
    from itertools import product

    cell = support(dimension)
    k = .02
    operator = _RegionOperator(HydraulicRegion(box(dimension, 1), k, {}, storage_rate=k * shift**2))
    x = np.broadcast_to(1.4, (1, dimension))
    fn = lambda y: 1 + np.sum(y*y, axis=1)
    value = operator.source_action(x, [(cell, fn)])[0]
    nodes, weights = roots_legendre(28)
    q = .5 * (np.array(list(product(nodes, repeat=dimension))) + 1)
    w = .5**dimension * np.prod(list(product(weights, repeat=dimension)), axis=1)
    r = np.linalg.norm(q - x, axis=1)
    if dimension == 2:
        kernel = (k0(shift * r) if shift else np.log(2 / r)) / (2 * np.pi)
    else:
        kernel = np.exp(-shift*r) / (4 * np.pi * r)
    reference = w @ (kernel * fn(q)) / k
    return {"relative_action_error": float(abs(value - reference) / abs(reference))}


def undrained_bem(alpha, dt, storage, conductivity, nu, d=2):
    """Exact uniaxial increment about an equilibrated hydrostatic state."""
    cell = support(d)
    spec, _ = region("column", d, nu=nu)
    vertices = np.asarray(spec["vertices"])
    bcs = []
    for i, conn in enumerate(spec["elements"]):
        x = vertices[conn]
        if np.allclose(x[:, 0], 0.):
            kinds = ["u"]*d
        elif np.allclose(x[:, 0], 1.):
            kinds = ["t"]*d
        else:
            kinds = ["t"]*d
            for j in range(1,d):
                if np.allclose(x[:,j],0.) or np.allclose(x[:,j],1.):
                    kinds[j]="u"
        bcs.append(dict(elements=[i], type=kinds, values=[0.]*d))
    spec["boundary_conditions"] = bcs
    model = dict(dimension=d, regions=[spec], solver=dict(backend="dense"),
                 integration=dict(boundary_order=24, self_order=64))
    baseline = OneWayElasticity(model)
    for condition in spec["boundary_conditions"]:
        face=vertices[np.asarray(spec["elements"][condition["elements"][0]])]
        if np.allclose(face[:,0],1.):
            condition["values"][0]=-20.
    mechanics = OneWayElasticity(model)
    mesh = mechanics.actions.regions[0]["mesh"]
    material = mechanics.actions.regions[0]["mat"]
    problem = FixedStressBEM(mechanics, [HydraulicRegion(mesh, conductivity, insulated(mesh))],
                             (), [[cell]], [storage], [alpha])
    hydrostatic = lambda x: 9.81 * (1 - x[:, -1])
    base = baseline.solve([[PressureCell(cell, {(0,)*d: 4.905, (0,)*(d-1)+(1,): -9.81})]], [alpha])
    def initial_strain(points):
        stress = base.evaluate(0, points)[2]
        return np.trace(stress, axis1=1, axis2=2) * (1 - 2 * material.nu) / material.E
    initial = problem.state_from_fields([hydrostatic], [initial_strain])
    source = [0.] if d==3 else [constant(0.)]
    answer = problem.advance(initial, source, dt)
    direct = problem.advance(initial, source, dt, monolithic=True)
    uniaxial = -20 / (material.lam + 2 * material.mu + alpha**2 / storage)
    p_delta = -alpha * uniaxial / storage
    pressure = np.asarray(answer.state.pressure) - initial.pressure
    strain = np.asarray(answer.state.volume_strain) - initial.volume_strain
    return {
        "pressure_error_kPa": float(np.max(abs(pressure - p_delta))),
        "strain_relative_error": float(np.max(abs(strain - uniaxial)) / abs(uniaxial)),
        "monolithic_pressure_relative": float(np.linalg.norm(
            np.asarray(answer.state.pressure) - direct.state.pressure) / np.linalg.norm(direct.state.pressure)),
        "physical_residual": answer.iterations[-1],
        "relative_mass_error": answer.global_relative_mass_error,
        "iterations": len(answer.iterations),
    }


def terzaghi(resolution):
    """1D independent Galerkin discretization and a Fourier-series oracle."""
    H, S, alpha, K, load = 6., .025, .8, .08, 1.7
    constrained = S + alpha**2 / H
    p0 = alpha * load / (H * constrained)
    modes = (np.arange(100) + .5) * np.pi
    dx = 1. / resolution
    dt = .1 / resolution
    t0 = .05
    grid = np.arange(resolution) * dx

    def analytic(z, t):
        coeff = (-1.)**np.arange(len(modes)) * 2 * p0 / modes
        return np.cos(np.outer(z, modes)) @ (coeff * np.exp(-K * modes**2 * t / constrained))

    def average(t):
        return np.sum((2 * p0 / modes**2) * np.exp(-K * modes**2 * t / constrained))

    measure = np.full(resolution, dx)
    A = np.diag(H * measure)
    Q = np.zeros_like(A)
    M, flow = np.zeros_like(A), np.zeros_like(A)
    for e in range(resolution):
        ids = np.arange(e, min(e + 2, resolution))
        local = np.ix_(ids, ids)
        size = len(ids)
        Q[e, ids] += alpha * dx / 2
        M[local] += S * dx / 6 * np.array([[2., 1.], [1., 2.]])[:size, :size]
        flow[local] += K / dx * np.array([[1., -1.], [-1., 1.]])[:size, :size]
    stabilized = Q.T @ np.linalg.solve(A, Q)
    problem = LinearBiotStep(A, Q, Q.T, M, flow, stabilized)
    p = analytic(grid, t0)
    force = -load * measure
    u = np.linalg.solve(A, force + Q @ p)
    start_mean = dx * (p[0] / 2 + p[1:].sum())
    worst_root, worst_residual, worst_balance = 0., 0., 0.
    max_pressure_error, max_settlement_error, max_outflow_error = 0., 0., 0.
    outward = 0.
    convergence = []
    for step in range(1, 2 * resolution + 1):
        answer = problem.solve(u, p, force, np.zeros(resolution), dt)
        direct = problem.solve(u, p, force, np.zeros(resolution), dt, monolithic=True)
        worst_root = max(worst_root, float(np.linalg.norm(answer.pressure - direct.pressure) /
                                          np.linalg.norm(direct.pressure)))
        worst_residual = max(worst_residual, answer.fluid_residual, answer.mechanical_residual)
        delta_content = (Q.T @ (answer.displacement - u) + M @ (answer.pressure - p)).sum()
        boundary_flux_weak = (flow @ answer.pressure).sum()
        worst_balance = max(worst_balance, abs(delta_content + dt * boundary_flux_weak) /
                            max(1e-12, abs(delta_content) + abs(dt * boundary_flux_weak)))
        u, p = answer.displacement, answer.pressure
        # The reaction at the drained node includes the truncated test-function
        # storage and strain terms; recover it independently from total storage.
        mean = dx * (p[0] / 2 + p[1:].sum())
        outward = constrained * (start_mean - mean)
        if step % resolution:
            continue
        now = t0 + step * dt
        exact = analytic(grid, now)
        settlement = -dx * sum(u)
        exact_settlement = (load - alpha * average(now)) / H
        exact_outflow = constrained * (average(t0) - average(now))
        max_pressure_error = max(max_pressure_error, float(np.linalg.norm(p - exact) / np.linalg.norm(exact)))
        max_settlement_error = max(max_settlement_error, abs(settlement - exact_settlement) / abs(exact_settlement))
        max_outflow_error = max(max_outflow_error, abs(outward - exact_outflow) / abs(exact_outflow))
        convergence.append((now, settlement, outward))
    return dict(pressure_relative=max_pressure_error, settlement_relative=max_settlement_error,
                outflow_relative=max_outflow_error, monolithic_relative=worst_root,
                residual=worst_residual, relative_mass=worst_balance, history=convergence)


def rigid_plate():
    spec, faces = region("plate", 2)
    kinds = (["u", "t"], ["t", "t"], ["t", "u"], ["t", "u"])
    spec["boundary_conditions"] = [
        dict(elements=panels, type=kind, values=[0., 0.]) for panels, kind in zip(faces, kinds)]
    model = dict(dimension=2, regions=[spec], solver=dict(backend="dense"))
    plate = LoadControlledPlate(model, 0, faces[3], 1, -1.)
    answer = plate.solve([[]], [0.])
    axial = answer.displacement[0][plate.weights != 0, 1]
    mat = plate.actions.regions[0]["mat"]
    exact = -(1 - mat.nu**2) / mat.E
    return dict(settlement_relative=float(np.max(abs(axial / exact - 1))),
                resultant_error=float(abs(plate.weights @ answer.traction[0][:, 1] + 1.)),
                force_imbalance=answer.relative_force_imbalance,
                boundary_residual=answer.boundary_residual)


def mandel_cryer(kind, resolution):
    """Independent symmetry-reduced Galerkin and analytical pressure series."""
    from scipy.linalg import eigh
    from scipy.optimize import brentq
    from scipy.special import roots_legendre

    E, nu, alpha, storage, k, load = 10., .25, .85, .008, .05, 1.
    shear = E / (2 * (1 + nu))
    bulk = E / (3 * (1 - 2 * nu))
    lame = bulk - 2 * shear / 3
    H = lame + 2 * shear
    local_storage = storage + alpha**2 / H
    if kind == "Mandel":
        c = alpha * (1 - lame / H)
        C = H - lame**2 / H
        nonlocal_storage = c**2 / C
        initial = c * load / C / (local_storage + nonlocal_storage)
        equation = lambda b: nonlocal_storage * np.sin(b) - (local_storage + nonlocal_storage) * b * np.cos(b)
        shape = lambda b, r: np.cos(np.outer(r, b)) - np.cos(b)
        weight = lambda r: np.ones_like(r)
    else:
        nonlocal_storage = 4 * shear * alpha**2 / (3 * H * bulk)
        initial = alpha * load / bulk / (local_storage + nonlocal_storage)
        equation = lambda b: (3 * nonlocal_storage * (np.sin(b) - b * np.cos(b))
                              - (local_storage + nonlocal_storage) * b*b * np.sin(b))
        shape = lambda b, r: np.sinc(np.outer(r, b) / np.pi) - np.sinc(b / np.pi)
        weight = lambda r: 3 * r**2

    intervals = np.arange(161) * np.pi / 2
    modes = []
    for a, b in zip(intervals[:-1], intervals[1:]):
        a = max(1e-3, a)
        if equation(a) * equation(b) < 0:
            modes.append(brentq(equation, a, b))
    modes = np.asarray(modes)
    q, w = roots_legendre(256)
    q = (q + 1.) / 2
    w = w / 2 * weight(q)
    shapes = shape(modes, q)
    mean = w @ shapes
    denominator = local_storage * (w @ (shapes**2)) + nonlocal_storage * mean**2
    coefficients = initial * (local_storage + nonlocal_storage) * mean / denominator
    times = np.geomspace(.003, 2., 140) * local_storage / k
    decay = np.exp(-np.outer(times, modes**2 * k / local_storage))
    density = shape(modes, np.array([0., .25, .5, .75]))
    exact = (decay * coefficients) @ density.T

    # Independent spatial discretization. Dirichlet data at r=1 is eliminated.
    mass, stiffness = np.zeros((resolution, resolution)), np.zeros((resolution, resolution))
    integral = np.zeros(resolution)
    sizes, quadrature = roots_legendre(4)
    dx = 1. / resolution
    theta = (sizes + 1) / 2
    basis = np.column_stack((1 - theta, theta))
    for i in range(resolution):
        weights = quadrature / 2 * dx * weight((i + theta) * dx)
        ids = np.arange(i, min(i + 2, resolution))
        ix = np.ix_(ids, ids)
        v = basis[:, :len(ids)]
        gradient = np.array([-1., 1.])[:len(ids)] / dx
        mass[ix] += v.T @ (weights[:, None] * v)
        stiffness[ix] += weights.sum() * np.outer(gradient, gradient)
        integral[ids] += weights @ v
    capacity = local_storage * mass + nonlocal_storage * np.outer(integral, integral)
    spectrum, vectors = eigh(k * stiffness, capacity)
    amplitude = vectors.T @ (initial * (local_storage + nonlocal_storage) * integral)
    nodal = (np.exp(-np.outer(times, spectrum)) * amplitude) @ vectors.T
    actual = nodal[:, [0, resolution // 4, resolution // 2, 3 * resolution // 4]]
    peak = int(np.argmax(exact[:, 0]))
    numerical_peak = int(np.argmax(actual[:, 0]))
    return dict(
        pressure_relative=float(np.linalg.norm(actual - exact) / np.linalg.norm(exact)),
        peak_error=float(abs(actual[numerical_peak, 0] - exact[peak, 0]) / exact[peak, 0]),
        peak_time_error=float(abs(times[numerical_peak] - times[peak]) / times[peak]),
        initial_pressure=float(initial), reference_peak_pressure=float(exact[peak, 0]),
        reference_peak_time=float(times[peak]), overshoot=float(exact[peak, 0] / initial - 1),
        overshoot_missing=float(exact[peak, 0] <= initial or actual[numerical_peak, 0] <= initial),
    )


def block_case(coupling, dt, constrained_storage):
    A = np.array([[4., -1., 0.], [-1., 4., -1.], [0., -1., 3.]])
    Q = coupling * np.array([[1., 0.], [.3, .5], [0., -1.]])
    B = Q.T
    M = constrained_storage * np.diag([1., 2.])
    K = np.array([[2., -1.], [-1., 1.]])
    L = B @ np.linalg.solve(A, Q)
    problem = LinearBiotStep(A, Q, B, M, K, L)
    u, p = np.array([.2, .1, -.2]), np.array([.3, .15])
    load, source = np.array([.2, 0., .5]), np.array([.7, -.1])
    actual = problem.solve(u, p, load, source, dt, tolerance=1e-10)
    exact = problem.solve(u, p, load, source, dt, monolithic=True)
    strain = B @ (actual.displacement - u)
    storage = M @ (actual.pressure - p)
    flux = dt * K @ actual.pressure
    supplied = dt * source
    balance = abs(sum(strain + storage + flux - supplied))
    denominator = sum(np.abs(v).sum() for v in (strain, storage, flux, supplied))
    return {
        "pressure_relative": float(np.linalg.norm(actual.pressure - exact.pressure) / np.linalg.norm(exact.pressure)),
        "displacement_relative": float(np.linalg.norm(actual.displacement - exact.displacement) / np.linalg.norm(exact.displacement)),
        "physical_fluid_residual": float(actual.fluid_residual),
        "physical_mechanical_residual": float(actual.mechanical_residual),
        "global_relative_mass": float(balance / denominator),
        "iterations": actual.iterations,
    }


def layered_convolution():
    from scipy.integrate import quad_vec
    from elasticbem.axial_diffusion import LayeredAffineParticular
    from elasticbem.seepage import AffineFluidField

    conductivity, rate = .4, 1.7
    shift = np.sqrt(rate/conductivity)
    cells = [SupportCell([[a,0], [b,0], [b,1], [a,1]]) for a,b in ((0,.4),(.4,1))]
    fields = [AffineFluidField(c.center, val, gradient) for c,val,gradient in
              zip(cells,(.8,-.3),([.6,.4],[-.2,.7]))]
    solution = LayeredAffineParticular.from_partition(list(zip(cells, fields)), conductivity, rate, 1e-14)
    points = np.array([[.01,.6],[.4,.2],[.59,.9],[.99,.5]])
    head, gradient = solution(points)
    reference = []
    for x,y in points:
        def integrand(t):
            f = fields[int(t >= .4)]
            value = f(np.array([[t,y]]))[0]
            kernel = np.exp(-shift*abs(t-x))/(2*conductivity*shift)
            return kernel*np.array([value, -shift*np.sign(x-t)*value, f.gradient[1]])
        edges = sorted({-np.inf,x,.4,np.inf})
        reference.append(sum(quad_vec(integrand,a,b,epsabs=1e-13)[0] for a,b in zip(edges,edges[1:])))
    reference = np.array(reference)
    return dict(value_absolute=float(np.max(abs(head-reference[:,0]))),
                gradient_absolute=float(np.max(abs(gradient-reference[:,1:]))))


def coupled_benchmark(script, *args):
    from runpy import run_path
    directory = Path(__file__).resolve().parents[2] / "validation/elastoplastic/P10_P14/transient"
    result = run_path(str(directory / (script + ".py")))["run"](*args)
    if script == "terzaghi_history":
        result.update({f"history_{key}": value for key,value in result["history_relative_l2"].items()})
        for name,degree in (("t50","0.5"),("t90","0.9")):
            result[name] = result["consolidation_times"][degree]["relative_error"]
    return result


def main():
    report = {
        "baseline_sha": subprocess.check_output(["git", "rev-parse", "origin/main"], text=True).strip(),
        "platform": platform.platform(), "python": platform.python_version(),
        "numpy": np.__version__, "scipy": scipy.__version__, "threads": 1,
        "checks": {}, "release_gates": {
            "P10": "UNDETERMINED", "P11": "UNDETERMINED", "P12": "UNDETERMINED",
            "P13": "UNDETERMINED", "P14": "NOT_RUN",
        },
    }

    selected = sys.argv[2:]
    def run(name, function, limits, *args):
        if selected and not any(name.startswith(prefix) for prefix in selected):
            return
        start = time.perf_counter()
        try:
            values = function(*args)
            failures = {key: values[key] for key, limit in limits.items()
                        if not np.isfinite(values[key]) or values[key] > limit}
            entry = dict(metrics=values, limits=limits, failures=failures,
                         status="FAIL" if failures else "PASS")
        except Exception as exc:
            entry = dict(status="FAIL", exception=f"{type(exc).__name__}: {exc}")
        entry["seconds"] = time.perf_counter() - start
        report["checks"][name] = entry
        print(name, entry["status"], entry.get("exception", entry.get("failures")), flush=True)

    exact = dict(head_absolute=1e-8, pressure_absolute_kPa=9.81e-8, flux_absolute_m_s=1e-8,
                 boundary_residual=1e-8, net_boundary_flux_m3_s=4e-9, interface_flux_defect_m3_s=4e-9)
    with threadpool_limits(limits=1):
        for d in (2, 3):
            for n in (1, 2, 3):
                for case in ("gradient", "layered", "zero", "neumann"):
                    run(f"P10-{d}D-{n}-{case}", steady, exact, d, n, case)
            run(f"P11-{d}D-column", one_way,
                dict(pressure_error_kPa=9.81e-8, settlement_relative=.02,
                     effective_stress_relative=.03, total_stress_relative=.03, boundary_residual=1e-8,
                     relative_force_imbalance=1e-7), d)
            for storage in (.0, .003):
                for dt in (.1, 1., 10.):
                    run(f"P12-{d}D-S{storage}-dt{dt}", transient,
                        dict(head_absolute=.006, pressure_absolute_kPa=.06, flux_absolute_m_s=.0004,
                             boundary_residual=1e-8), d, storage, dt)
            for shift in (0., 0.01, 1., 10.):
                run(f"P12-{d}D-independent-volume-shift{shift}", transient_volume_oracle,
                    {"relative_action_error": 1e-8}, d, shift)
        run("P11-2D-bonded-two-strata", one_way_layered,
            dict(stress_relative=.03, fem_stress_relative=.03, settlement_relative=.02, pressure_error=9.81e-8, boundary_residual=1e-8,
                 relative_force_imbalance=1e-7))
        run("P11-3D-bonded-two-strata", one_way_layered,
            dict(stress_relative=.03, fem_stress_relative=.03, settlement_relative=.02, fem_settlement_relative=.02,
                 pressure_error=9.81e-8, boundary_residual=1e-8, relative_force_imbalance=1e-7), 3)
        for boundary, supports in ((2, 1), (4, 1), (1, 3), (1, 5)):
            run(f"P11-refine-boundary{boundary}-supports{supports}", one_way_layered,
                dict(stress_relative=.03, fem_stress_relative=.03, settlement_relative=.02, fem_settlement_relative=.02,
                     pressure_error=9.81e-8, boundary_residual=1e-8, relative_force_imbalance=1e-7),
                2, .01, boundary, supports)
        for dim in (2, 3):
            run(f"P11-{dim}D-flowing-strata", one_way_layered,
                dict(stress_relative=.03, fem_stress_relative=.03, settlement_relative=.02, fem_settlement_relative=.02,
                     pressure_error=9.81e-8, boundary_residual=1e-8, relative_force_imbalance=1e-7), dim, .01)
        for divisions in (1, 2, 4):
            for step in (.025, .05, .1):
                run(f"P12-drained-mode-n{divisions}-dt{step}", drained_diffusion,
                    dict(pressure_relative=.02, drainage_relative=.02), divisions, step)
        for dim in (2, 3):
            run(f"P12-affine-particular-{dim}D", affine_particular_step,
                dict(pressure_absolute=1e-8, flux_absolute=1e-8,
                     radial_pressure_difference=1e-6, net_flux=1e-9), dim)
        from verify_axial_drainage import drainage_run
        for steps in (32, 64):
            run(f"P12-single-drain-n64-t{steps}", drainage_run,
                dict(max_observed_pressure=.02, max_observed_outflow=.02,
                     worst_increment_mass=1e-7, cumulative_mass=1e-7), 64, steps)
        run("P12-layered-convolution", layered_convolution, dict(value_absolute=1e-8, gradient_absolute=1e-6))
        run("P12-axial-convolution", axial_convolution, dict(value_absolute=1e-8, gradient_absolute=1e-6))
        for rate in (0., 1., 30.):
            run(f"P12-affine-radial-rate{rate}", affine_radial_response,
                dict(value_relative=1e-8, gradient_relative=1e-6), rate)
        run("P12-1D-time-order", temporal_order, dict(order_defect=.1, relative_mass=1e-7))
        for coupling in (0., .7):
            for dt in (.01, .1, 1.):
                for storage in (.0, .01):
                    run(f"P13-algebra-alpha{coupling}-dt{dt}-S{storage}", block_case,
                        dict(pressure_relative=1e-6, displacement_relative=1e-6,
                             physical_fluid_residual=1e-8, physical_mechanical_residual=1e-8,
                             global_relative_mass=1e-7), coupling, dt, storage)
        for n in (16, 32, 64):
            run(f"P13-Terzaghi-independent-1D-n{n}", terzaghi,
                dict(pressure_relative=.02, settlement_relative=.02, outflow_relative=.02,
                     monolithic_relative=1e-6, residual=1e-8, relative_mass=1e-7), n)
        run("P14-rigid-plate", rigid_plate, dict(settlement_relative=1e-6, resultant_error=1e-8,
                                                force_imbalance=1e-7, boundary_residual=1e-8))
        for reference in ("Mandel", "Cryer"):
            for n in (32, 64, 128):
                run(f"P14-independent-{reference}-n{n}", mandel_cryer,
                    dict(pressure_relative=.03, peak_error=.03, peak_time_error=.05,
                         overshoot_missing=0.), reference, n)
        for alpha, dt, storage, conductivity, nu in (
                (0., 1., .001, .02, .3), (.7, 1., .001, .02, .3),
                (.7, .1, .0003, .002, .45)):
            run(f"P14-undrained-alpha{alpha}-dt{dt}-S{storage}", undrained_bem,
                dict(pressure_error_kPa=1e-5, strain_relative_error=.02,
                     monolithic_pressure_relative=1e-6, physical_residual=1e-8,
                     relative_mass_error=1e-7), alpha, dt, storage, conductivity, nu)
        run("P14-3D-undrained-general-mesh",undrained_bem,
            dict(pressure_error_kPa=1e-5, strain_relative_error=.02,monolithic_pressure_relative=1e-6,
                 physical_residual=1e-8,relative_mass_error=1e-7),.7,.1,.003,.02,.3,3)
        run("P13-Terzaghi-BEM-history", coupled_benchmark,
            dict(max_reported_pressure=.02,max_reported_drainage=.02,max_reported_settlement=.02,
                 history_pressure=.02,history_drainage=.02,history_settlement=.02,
                 final_settlement_relative=.01,t50=.03,t90=.03,max_mass=1e-7,
                 fixed_history_mass=1e-7,fixed_history_residual=1e-8,fixed_history_pressure_difference=1e-6,
                 fixed_history_settlement_difference=1e-6,fixed_pressure_difference=1e-6,
                 fixed_settlement_difference=1e-6,fixed_mass=1e-7,fixed_residual=1e-8),
            "terzaghi_history",4,16,.0025)
        run("P14-Mandel-plane-strain-history",coupled_benchmark,
            dict(max_pressure_error=.03,max_settlement_error=.03,max_lateral_error=.03,initial_pressure_error=.02,
                 peak_pressure_relative=.03,peak_time_relative=.05,final_settlement_error=.02,max_mass=1e-7),
            "mandel_history",4,8,.0025)
        run("P14-Cryer-spherical-boundary-history",coupled_benchmark,
            dict(max_pressure_error=.03,displacement_relative=.03,max_settlement_error=.03,
                 initial_pressure_relative=.02,final_settlement_error=.02,peak_error=.03,
                 peak_time_error=.05,max_mass=1e-7),"cryer_sphere",128,.00015625)
        for nu,dt,k in ((.45,.1,.002),(.49,.01,.0002),(.495,1.,.00002)):
            run(f"P14-bonded-undrained-nu{nu}",coupled_benchmark,
                dict(pressure_error=.02,strain_error=.02,oscillation_amplitude=1e-6,pressure_root_difference=1e-6,
                     mass=1e-7,interface_flux_defect=1e-8,residual=1e-8),"bonded_increment",nu,dt,k)
    import hashlib
    root = Path(__file__).parent
    report["source_sha256"] = {
        name: hashlib.sha256((root / name).read_bytes()).hexdigest()
        for name in ("elasticbem/seepage.py", "elasticbem/poroelastic.py", "elasticbem/hydro_bem.py", "elasticbem/axial_diffusion.py", "elasticbem/plastic_integrals.py", "elasticbem/rules.py", "elasticbem/spherical_diffusion.py", "verify_axial_drainage.py", "verify_hydro.py")
    }
    for path in sorted((root.resolve().parents[1]/"validation/elastoplastic/P10_P14/transient").glob("*.py")):
        report["source_sha256"][str(path.relative_to(root.resolve().parents[1]))]=hashlib.sha256(path.read_bytes()).hexdigest()
    steady_checks = [v for k, v in report["checks"].items() if k.startswith("P10-")]
    if len(steady_checks) == 24:
        report["release_gates"]["P10"] = (
            "PASS" if all(case["status"] == "PASS" for case in steady_checks) else "FAIL")
    required_p11 = {
        "P11-2D-column", "P11-3D-column", "P11-2D-bonded-two-strata", "P11-3D-bonded-two-strata",
        "P11-2D-flowing-strata", "P11-3D-flowing-strata",
        *(f"P11-refine-boundary{b}-supports{c}" for b, c in ((2, 1), (4, 1), (1, 3), (1, 5))),
    }
    if required_p11 <= report["checks"].keys():
        report["release_gates"]["P11"] = (
            "PASS" if all(report["checks"][k]["status"] == "PASS" for k in required_p11) else "FAIL")
    required_p12 = {
        *(f"P12-{d}D-S{storage}-dt{dt}" for d in (2,3) for storage in (0.,.003) for dt in (.1,1.,10.)),
        *(f"P12-{d}D-independent-volume-shift{shift}" for d in (2,3) for shift in (0.,.01,1.,10.)),
        *(f"P12-drained-mode-n{n}-dt{dt}" for n in (1,2,4) for dt in (.025,.05,.1)),
        *(f"P12-affine-particular-{d}D" for d in (2,3)),
        *(f"P12-affine-radial-rate{r}" for r in (0.,1.,30.)),
        "P12-axial-convolution", "P12-layered-convolution", "P12-1D-time-order",
        "P12-single-drain-n64-t32", "P12-single-drain-n64-t64",
    }
    if required_p12 <= report["checks"].keys():
        report["release_gates"]["P12"] = (
            "PASS" if all(report["checks"][k]["status"] == "PASS" for k in required_p12) else "FAIL")
    required_p13 = {
        *(f"P13-algebra-alpha{a}-dt{t}-S{v}" for a in (0.,.7) for t in (.01,.1,1.) for v in (0.,.01)),
        *(f"P13-Terzaghi-independent-1D-n{n}" for n in (16,32,64)), "P13-Terzaghi-BEM-history",
    }
    required_p14 = {
        "P14-3D-undrained-general-mesh","P14-rigid-plate","P14-Mandel-plane-strain-history","P14-Cryer-spherical-boundary-history",
        *(f"P14-independent-{kind}-n{n}" for kind in ("Mandel","Cryer") for n in (32,64,128)),
        *(f"P14-bonded-undrained-nu{nu}" for nu in (.45,.49,.495)),
        *(f"P14-undrained-alpha{a}-dt{t}-S{v}" for a,t,v in ((0.,1.,.001),(.7,1.,.001),(.7,.1,.0003))),
    }
    for phase,required in (("P13",required_p13),("P14",required_p14)):
        checks=report["checks"]
        if any(checks[k]["status"]!="PASS" for k in required.intersection(checks)):
            report["release_gates"][phase]="FAIL"
        elif required<=checks.keys():
            report["release_gates"][phase]="PASS"
        elif required.intersection(checks):
            report["release_gates"][phase]="UNDETERMINED"
    report["release_scope"] = {
        "P13":"Plane-strain drained Terzaghi; reported output interval .02 s, internal step .0025 s.",
        "P14":"Plane-strain Mandel, angular-integrated 3D homogeneous spherical Cryer, and closed bonded columns.",
        "Cryer_unstructured_3D":"Not certified. See transient/RESULTS.md for tetrahedral octant diagnostics."
    }
    report["peak_rss_kib"] = peak_kib()
    output = Path(sys.argv[1])
    output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return int(any(item["status"] != "PASS" for item in report["checks"].values()))


if __name__ == "__main__":
    sys.exit(main())
