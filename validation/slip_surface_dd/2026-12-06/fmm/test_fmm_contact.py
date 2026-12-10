"""Unit tests for the opt-in DD contact backends (fmm_contact.py). Small cut model; run with pytest."""
import numpy as np
import pytest
from common_fmm import model_for
from elasticbem.gravity_fmm import GravityFMM
from elasticbem.operators import FMM, Dense
from elasticbem.slip_surface_dd import fmm_contact as fc
from elasticbem.slip_surface_dd.contact import ClosedInterface
from elasticbem.slip_surface_dd.opening import OpeningInterface

GID, CHORD, SP = "G177", 1.0, 2.0  # coarse: fast


class _EyeLU:
    def solve(self, B):
        return np.array(B, float, copy=True)


def _mock_linear(A):
    A = np.asarray(A, float)
    lin = object.__new__(fc.FastLinear)
    lin.n = A.shape[0]; lin.direct = False
    lin.stats = dict(backend="fmm", n=lin.n, gmres_columns=0, gmres_iterations_max=0,
                     gmres_matvec_blocks=0, gmres_true_residual_max=0.)
    lin.lu = _EyeLU()
    lin.matvec_many = lambda Z: A @ Z
    return lin


@pytest.fixture(scope="module")
def model():
    return model_for(GID, CHORD, SP)


@pytest.fixture(scope="module")
def dense(model):
    return ClosedInterface(model, backend="dense")


def test_default_backend_is_dense(dense, monkeypatch):
    monkeypatch.delenv("DD_BEM_BACKEND", raising=False)
    assert fc.selected_backend() == "dense" and dense.backend == "dense" and dense.factor is not None


def test_unknown_backend_rejected():
    with pytest.raises(ValueError):
        fc.selected_backend("hmatrix")


def test_unknown_maps_reproduce_decode(dense):
    a = dense.boundary
    Cu, Ct = fc.unknown_maps(a)
    z = np.random.default_rng(1).normal(size=a.n)
    uu, tt = a.decode(z)
    assert np.array_equal(Cu @ z, np.concatenate([u.ravel() for u in uu]))
    assert np.array_equal(Ct @ z, np.concatenate([t.ravel() for t in tt]))


def test_direct_assembly_equals_matvec_matrix(dense):
    a = dense.boundary
    lin = fc.FastLinear(dense, "gravity_fmm")
    M = np.column_stack([a.matvec(c) for c in np.eye(a.n)])
    assert np.max(abs(lin.matrix - M)) <= 1e-12 * np.max(abs(M))


def test_raw_many_matches_single_and_dense(dense):
    r = dense.regions[1]; mesh, mat = r["mesh"], r["mat"]
    F = FMM(mesh, mat, p=6, leaf=8, theta=.5)
    rng = np.random.default_rng(2); n = len(mesh.x)
    T = rng.normal(size=(n, 2, 3)); U = rng.normal(size=(n, 2, 3))
    many = fc.apply_many(F, T, U)
    for k in range(3):
        one = F.apply(T[:, :, k], U[:, :, k])
        assert np.max(abs(many[:, :, k] - one)) <= 1e-12 * np.max(abs(one))
    ref = fc.apply_many(Dense(mesh, mat), T, U)
    assert np.linalg.norm(many - ref) / np.linalg.norm(ref) < 1e-4


# coarse test mesh (spacing 2 m): measured bonded difference 1.0e-6 (gravity FMM, theta .5); production meshes ~1e-9 in F
@pytest.mark.parametrize("backend,tol", [("gravity_fmm", 1e-5), ("fmm", 1e-5), ("auto", 1e-5)])
def test_backend_matches_dense(model, dense, backend, tol):
    fast = ClosedInterface(model, backend=backend)
    for name in ("bonded", "response", "shear_response", "pressure_response", "base_traction"):
        a, b = getattr(fast, name), getattr(dense, name)
        assert np.linalg.norm(a - b) / np.linalg.norm(b) < tol, name
    jn, jd = fast.jump_response(fast.normal), dense.jump_response(dense.normal)
    assert np.linalg.norm(jn - jd) / np.linalg.norm(jd) < tol


def test_compressed_far_many_matches_uncompressed(dense):
    r = dense.regions[1]; mesh, mat = r["mesh"], r["mat"]
    F = FMM(mesh, mat, p=8, leaf=8, theta=.5)
    assert len(F.groups) > 0
    rng = np.random.default_rng(3); n = len(mesh.x)
    T = rng.normal(size=(n, 2, 5)); U = rng.normal(size=(n, 2, 5))
    ref = fc._far_many(F, T, U, compress=False)
    got = fc._far_many(F, T, U, compress=True)
    assert F._many_plan_cache["univ"] is not None
    assert np.linalg.norm(got - ref) / np.linalg.norm(ref) <= 1e-12


@pytest.mark.parametrize("compress_first", [False, True])
@pytest.mark.parametrize("traction", [False, True])
def test_compression_choice_is_independent_of_call_history(dense, compress_first, traction):
    """Issue #25: cached compression must not change False or default evaluations."""
    r = dense.regions[1]; mesh, mat = r["mesh"], r["mat"]
    reference = FMM(mesh, mat, p=8, leaf=8, theta=.5)
    F = FMM(mesh, mat, p=8, leaf=8, theta=.5)
    rng = np.random.default_rng(3); n = len(mesh.x)
    T = rng.normal(size=(n, 2, 5)); U = rng.normal(size=(n, 2, 5))
    if not traction:
        T = None
    far_ref = fc._far_many(reference, T, U, compress=False)
    raw_ref = fc.raw_many(reference, T, U)
    apply_ref = fc.apply_many(reference, T, U)
    if not compress_first:
        np.testing.assert_array_equal(fc._far_many(F, T, U, compress=False), far_ref)
    compressed = fc._far_many(F, T, U, compress=True)
    plan = F._many_plan_cache
    assert plan["univ"] is not None
    assert np.linalg.norm(compressed - far_ref) / np.linalg.norm(far_ref) <= 1e-12

    class TrackedBasis(dict):
        reads = 0

        def __getitem__(self, key):
            self.reads += 1
            return super().__getitem__(key)

    basis = TrackedBasis(plan["univ"])
    plan["univ"] = basis
    # Observe the selected branch, since the numerical difference can be only a few ULPs.
    far_after = fc._far_many(F, T, U, compress=False)
    raw_after = fc.raw_many(F, T, U)
    apply_after = fc.apply_many(F, T, U)
    assert basis.reads == 0, "uncompressed calls accessed the cached compressed basis"
    np.testing.assert_array_equal(far_after, far_ref)
    np.testing.assert_array_equal(raw_after, raw_ref)
    np.testing.assert_array_equal(apply_after, apply_ref)
    np.testing.assert_array_equal(fc._far_many(F, T, U, compress=True), compressed)
    assert basis.reads > 0  # Explicit compression still selects and reuses the basis.


def test_displacement_gravity_fmm_matches_full_gravity_fmm(dense):
    for r in dense.regions:
        mesh, mat = r["mesh"], r["mat"]
        u_ref, _ = GravityFMM(mesh, mat, mesh.x, p=8, leaf=4, theta=.5, max_points=200_000_000).evaluate()
        u_got, _ = fc.DisplacementGravityFMM(mesh, mat, mesh.x, p=8, leaf=4, theta=.5, max_points=200_000_000).evaluate()
        assert np.linalg.norm(u_got - u_ref) / np.linalg.norm(u_ref) <= 1e-13


def test_gmres_mixed_convergence_issue23():
    """Issue #23: columns converging at different Arnoldi steps must freeze individually."""
    A = np.diag([2.0, 3.0, 4.0])
    B = np.array([[1.0, 0.0], [0.0, 1.0], [0.0, 1.0]])
    expected = np.array([[0.5, 0.0], [0.0, 1.0 / 3.0], [0.0, 0.25]])

    # Minimal mixed case: col 0 finishes in 1 step, col 1 needs 2 steps.
    X = _mock_linear(A)._gmres(B)
    np.testing.assert_allclose(X, expected, rtol=1e-13, atol=1e-13)

    # Swapped right-hand sides.
    X_swap = _mock_linear(A)._gmres(B[:, ::-1])
    np.testing.assert_allclose(X_swap, expected[:, ::-1], rtol=1e-13, atol=1e-13)

    # Mixed with zero right-hand sides.
    B_zero = np.column_stack([np.zeros(3), B[:, 0], np.zeros(3), B[:, 1]])
    exp_zero = np.column_stack([np.zeros(3), expected[:, 0], np.zeros(3), expected[:, 1]])
    X_zero = _mock_linear(A)._gmres(B_zero)
    np.testing.assert_allclose(X_zero, exp_zero, rtol=1e-13, atol=1e-13)
    assert np.all(X_zero[:, [0, 2]] == 0.0)

    # Agreement with batch width 1.
    X_single = np.column_stack([_mock_linear(A)._gmres(B[:, [c]]) for c in range(B.shape[1])])
    np.testing.assert_allclose(X, X_single, rtol=1e-13, atol=1e-13)


def test_gmres_already_converged_and_restarted_mixed(monkeypatch):
    """Columns already exact at X=M^-1 B or converging in different cycles must stay accurate."""
    monkeypatch.setenv("DD_BEM_GMRES_RESTART", "2")
    A = np.diag([1.0, 2.0, 3.0, 4.0, 5.0])
    # col 0 exact immediately (A[0,0]=1), col 1 in 1 step, col 2 needs >2 steps (restart).
    B = np.array([
        [3.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0],
    ])
    expected = np.linalg.solve(A, B)
    X = _mock_linear(A)._gmres(B)
    np.testing.assert_allclose(X, expected, rtol=1e-12, atol=1e-12)
    X_single = np.column_stack([_mock_linear(A)._gmres(B[:, [c]]) for c in range(B.shape[1])])
    np.testing.assert_allclose(X, X_single, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("B", [
    np.array([[1.0, 0.0], [0.0, 1.0], [0.0, 1.0]]),  # breakdown at k=0 on singular col 0
    np.array([[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]),  # breakdown at k=1 on singular col 0
])
def test_gmres_singular_breakdown_raises_runtime_error(B):
    """Unlucky breakdown with unmet true residual must raise RuntimeError (not LinAlgError)."""
    A = np.diag([0.0, 3.0, 4.0])
    with pytest.raises(RuntimeError, match="Batched GMRES did not reach the tolerance"):
        _mock_linear(A)._gmres(B)


def test_gmres_block_width_one_matches_batched_on_mesh(model, monkeypatch):
    """On a real BEM cut mesh, DD_BEM_BLOCK=1 agrees with default batched solves."""
    c_batched = ClosedInterface(model, backend="fmm")
    o_batched = OpeningInterface(c_batched)
    monkeypatch.setenv("DD_BEM_BLOCK", "1")
    B = c_batched.linear._jump_rhs(c_batched.normal)[:, :4]
    X_w1 = c_batched.linear.solve(-B)
    X_ref = o_batched.normal_response[:, :4] / o_batched.orient
    assert np.linalg.norm(X_w1 - X_ref) / np.linalg.norm(X_ref) <= 1e-11


def test_auto_mixed_dense_and_fmm_matches_dense(model, dense):
    """Mixed region operators (region 0 dense, region 1 FMM) in FastLinear('auto') match dense."""
    c = ClosedInterface(model, backend="fmm")
    # Replace region 0's operator with Dense to exercise the mixed auto GMRES path.
    r0 = c.regions[0]
    r0["op"] = Dense(r0["mesh"], r0["mat"])
    lin = fc.FastLinear(c, "auto")
    assert not lin.direct and lin.stats["auto_backends"] == ["dense", "fmm"]
    rhs = c.rhs - c.boundary.apply(c.boundary.u0, c.boundary.t0)
    bonded, resp = lin.solve_bonded_and_jump(rhs, c.tangent)
    assert np.linalg.norm(bonded - dense.bonded) / np.linalg.norm(dense.bonded) < 1e-5
    assert np.linalg.norm(resp - dense.response) / np.linalg.norm(dense.response) < 1e-5
