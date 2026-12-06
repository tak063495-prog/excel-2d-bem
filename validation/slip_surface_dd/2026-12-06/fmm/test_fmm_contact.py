"""Unit tests for the opt-in DD contact backends (fmm_contact.py). Small cut model; run with pytest."""
import numpy as np
import pytest
from common_fmm import model_for
from elasticbem.operators import FMM, Dense
from elasticbem.slip_surface_dd import fmm_contact as fc
from elasticbem.slip_surface_dd.contact import ClosedInterface

GID, CHORD, SP = "G177", 1.0, 2.0  # coarse: fast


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
@pytest.mark.parametrize("backend,tol", [("gravity_fmm", 1e-5), ("fmm", 1e-5)])
def test_backend_matches_dense(model, dense, backend, tol):
    fast = ClosedInterface(model, backend=backend)
    for name in ("bonded", "response", "shear_response", "pressure_response", "base_traction"):
        a, b = getattr(fast, name), getattr(dense, name)
        assert np.linalg.norm(a - b) / np.linalg.norm(b) < tol, name
    jn, jd = fast.jump_response(fast.normal), dense.jump_response(dense.normal)
    assert np.linalg.norm(jn - jd) / np.linalg.norm(jd) < tol
