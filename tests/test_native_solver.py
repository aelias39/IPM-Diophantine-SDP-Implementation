"""Exact equivalence and stale-data guards for the native solver path."""

import random

import pytest
import sympy as sp

from sdp_ipm import SDPProblem
from sdp_ipm._linalg import ExactFactorization, as_qq, symbolic
from sdp_ipm.exact import bit_statistics, is_psd
from sdp_ipm.problem import Geometry
from sdp_ipm.solver import _NewtonWorkspace, newton_step, round_iterate


@pytest.mark.parametrize("size", [1, 3, 6])
@pytest.mark.parametrize("columns", [1, 3])
def test_direct_solve_with_pivoting_multiple_rhs_and_reuse(size, columns):
    rng = random.Random(82 + size + columns)
    a = sp.Matrix(size, size, lambda i, j: sp.Rational(rng.randrange(-5, 6), rng.randrange(1, 13)))
    a = a*a.T + sp.eye(size)
    if size > 1:
        # Force a zero initial pivot without making the matrix singular.
        a[0, :] = a[0, :] - a[0, 0]/a[1, 0]*a[1, :]
    rhs = sp.Matrix(size, columns, lambda i, j: sp.Rational(i-j+1, 17))
    native_a, native_b = as_qq(a), as_qq(rhs)
    factor = ExactFactorization(native_a)
    for b in (native_b, native_b.scalarmul(sp.QQ(7, 3)), native_b):
        result = factor.solve(b)
        assert symbolic(result) == a.inv()*symbolic(b)
        assert symbolic(native_a) == a
        assert symbolic(native_b) == rhs


def test_empty_solve_and_invalid_dimensions():
    empty = as_qq(sp.zeros(0))
    assert ExactFactorization(empty).solve(as_qq(sp.zeros(0, 2))).shape == (0, 2)
    with pytest.raises(ValueError, match="square"):
        ExactFactorization(as_qq(sp.zeros(2, 3)))
    with pytest.raises(ValueError, match="shape"):
        ExactFactorization(as_qq(sp.eye(2))).solve(as_qq(sp.zeros(3, 1)))


@pytest.mark.parametrize("method", ["constraints", "nullspace", "auto"])
def test_workspace_recomputes_parameter_and_cost_dependent_values(method):
    X = sp.Matrix([[2, sp.Rational(1, 3)], [sp.Rational(1, 3), 3]])
    C = sp.Matrix([[1, 2], [2, -1]])
    problem = SDPProblem(C, [sp.eye(2), 2*sp.eye(2)], [5, 10], X)
    geometry, native_x = Geometry(problem), as_qq(X)
    work = _NewtonWorkspace(geometry, native_x, method)
    for cost, eta in ((C, sp.Rational(1, 7)), (C, sp.Rational(3, 11)), (-C, sp.S.Zero)):
        native = newton_step(geometry, native_x, as_qq(cost), eta, method=method, _workspace=work)
        fresh = newton_step(geometry, X, cost, eta, method=method)
        assert symbolic(native.direction) == fresh.direction
        assert symbolic(native.multipliers) == fresh.multipliers
        assert symbolic(native.inverse) == fresh.inverse
        assert native.decrement_squared == fresh.decrement_squared
    with pytest.raises(ValueError, match="workspace"):
        newton_step(geometry, as_qq(2*X), C, 1, method=method, _workspace=work)
    with pytest.raises(ValueError, match="workspace"):
        newton_step(Geometry(problem), native_x, C, 1, method=method, _workspace=work)
    # Public mutable inputs must never reuse an earlier cached inverse.
    X[0, 0] += 1
    assert newton_step(geometry, X, C, 1).inverse == X.inv()


def test_original_constraint_batch_includes_redundant_rows():
    A = [sp.eye(2), 2*sp.eye(2), sp.diag(1, -1)]
    p = SDPProblem(sp.eye(2), A, [2, 4, 0], sp.eye(2))
    g = Geometry(p)
    assert len(g.A) == 2 and g._original_constraints.operator.shape[0] == 3
    for X in (sp.eye(2), sp.zeros(2), sp.diag(1, 2), sp.Matrix([[1, 1], [1, 1]])):
        expected = all(sp.trace(a*X) == b for a, b in zip(A, p.b))
        assert bool(g.equalities_hold(as_qq(X))) == expected


@pytest.mark.parametrize("strict", [False, True])
def test_native_psd_and_bit_checks_match_public_path(strict):
    rng = random.Random(35)
    for _ in range(40):
        a = sp.Matrix(3, 3, lambda i, j: sp.Rational(rng.randrange(-5, 6), 19))
        a += a.T
        assert is_psd(as_qq(a), strict=strict) == is_psd(a, strict=strict)
        assert bit_statistics(as_qq(a)) == bit_statistics(a)
    huge = sp.diag(sp.Rational(2**20000+1, 2**19999+3), 0)
    assert is_psd(as_qq(huge), strict=strict) == (not strict)
    assert bit_statistics(as_qq(huge)) == bit_statistics(huge)
    with pytest.raises(ValueError, match="symmetric"):
        is_psd(as_qq(sp.Matrix([[1, 2], [0, 1]])))


def test_native_rounding_matches_public_formula_and_is_independent_of_storage():
    p = SDPProblem(sp.eye(3), [sp.eye(3)], [3], sp.eye(3))
    g = Geometry(p)
    X = g.reconstruct([sp.Rational(i+1, 100003) for i in range(len(g.basis))])
    public, error = round_iterate(g, X)
    native, native_error = round_iterate(g, as_qq(X))
    assert symbolic(native) == public and native_error == error
    assert g.equalities_hold(native) and is_psd(native, strict=True)
