import pytest
import sympy as sp

from sdp_ipm import SDPProblem
from sdp_ipm.exact import inner, is_psd
from sdp_ipm.problem import Geometry
from sdp_ipm.solver import newton_step, round_iterate


def test_geometry_nullspace_and_affine_roundtrip():
    a = sp.Matrix([[2, 3, 0], [3, 1, 1], [0, 1, 4]])
    p = SDPProblem(sp.eye(3), [a, 2*a, sp.eye(3)], [7, 14, 3], sp.eye(3))
    g = Geometry(p)
    assert len(g.A) == 2
    assert len(g.basis) == 4
    for i, b in enumerate(g.basis):
        assert all(inner(a, b) == 0 for a in p.A)
        assert 0 < inner(b, b) <= 1
        assert all(inner(b, c) == 0 for c in g.basis[:i])
    coordinates = [sp.Rational(i, 13) for i in range(4)]
    X = g.reconstruct(coordinates)
    assert g.coordinates(X) == tuple(coordinates)
    assert g.project(a) == sp.zeros(3)


def test_newton_equations_against_independent_coordinate_hessian():
    X = sp.Matrix([[3, 1, 0], [1, 2, 1], [0, 1, 2]])
    C = sp.Matrix([[1, -2, 1], [-2, 0, 2], [1, 2, 3]])
    p = SDPProblem(C, [sp.eye(3)], [7], X)
    g = Geometry(p)
    eta = sp.Rational(2, 17)
    N = newton_step(g, X, C, eta)
    inv = X.inv()
    B = g.basis
    H = sp.Matrix(len(B), len(B), lambda i, j: sp.trace(inv * B[i] * inv * B[j]))
    gradient = sp.Matrix([inner(eta*C-inv, b) for b in B])
    direction = -H.inv() * gradient
    reconstructed = sum((v*b for v, b in zip(direction, B)), sp.zeros(3))
    assert N.direction == reconstructed
    assert all(inner(a, N.direction) == 0 for a in p.A)
    assert N.decrement_squared == (gradient.T * H.inv() * gradient)[0]


def test_auxiliary_sign_from_section_four():
    X = sp.diag(sp.Rational(1, 9), sp.Rational(8, 9))
    g = Geometry(SDPProblem(sp.diag(1, 2), [sp.eye(2)], [1], X))
    C = g.project(X.inv())
    assert newton_step(g, X, C, 1).direction == sp.zeros(2)
    assert newton_step(g, X, -C, 1).decrement_squared > sp.Rational(1, 16)


def test_rounding_preserves_nondiagonal_affine_constraints():
    a = sp.Matrix([[1, 1], [1, 2]])
    p = SDPProblem(sp.eye(2), [a], [3], sp.eye(2))
    g = Geometry(p)
    X = g.reconstruct([sp.Rational(1123581321, 10**11), sp.Rational(-17171717, 10**11)])
    rounded, local_error = round_iterate(g, X)
    assert inner(a, rounded) == 3
    assert is_psd(rounded, strict=True)
    assert 0 <= local_error < sp.Rational(1, 1024)
    assert rounded != X


@pytest.mark.parametrize("C,A,b,X0", [
    ([[1, 2]], [], [], [[1]]),
    ([[1, 2], [0, 1]], [], [], sp.eye(2)),
    (sp.eye(2), [sp.eye(3)], [1], sp.eye(2)),
    (sp.eye(2), [sp.eye(2)], [], sp.eye(2)),
    (sp.eye(2), [sp.eye(2)], [1], sp.eye(2)),
    (sp.eye(2), [], [], sp.diag(1, 0)),
    (sp.eye(2), [], [], sp.diag(1, -1)),
])
def test_invalid_problems(C, A, b, X0):
    with pytest.raises(ValueError):
        SDPProblem(C, A, b, X0)


@pytest.mark.parametrize("r,R", [(0, 2), (2, 1), (None, 2), (1, None), (-1, 3)])
def test_bad_geometry_bounds(r, R):
    with pytest.raises(ValueError):
        SDPProblem(sp.eye(2), [], [], sp.eye(2), r=r, R=R)
