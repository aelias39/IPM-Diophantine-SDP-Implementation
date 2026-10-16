import pytest
import sympy as sp

from sdp_ipm import solve
from sdp_ipm.exact import is_psd
from sdp_ipm.sos import (gram_polynomial, gram_problem, large_coefficient_case,
                         rotated_large_coefficient_case, weighted_squares)
from sdp_ipm.problem import Geometry
from sdp_ipm.solver import newton_step


@pytest.mark.parametrize("exponent", [0, 6, 12, 20])
def test_large_integer_sos_certificate(exponent):
    case = large_coefficient_case(exponent)
    assert is_psd(case.problem.X0, strict=True)
    assert gram_polynomial(case.problem.X0, case.monomials) == case.polynomial
    result = solve(case.problem, "1e-6")
    assert result.iterations > 0  # Not merely returning the supplied SOS witness.
    assert result.certificate.valid
    assert 0 <= result.objective - case.optimum <= sp.Rational(1, 10**6)
    assert gram_polynomial(result.X, case.monomials) == case.polynomial
    terms = weighted_squares(result.X, case.monomials)
    assert all(weight > 0 for weight, _ in terms)
    assert sp.expand(sum(weight * poly**2 for weight, poly in terms)) == case.polynomial


def test_kernel_and_constraint_newton_systems_agree():
    p = large_coefficient_case(3).problem
    g = Geometry(p)
    a = newton_step(g, p.X0, p.C, sp.Rational(1, 100), method="constraints")
    b = newton_step(g, p.X0, p.C, sp.Rational(1, 100), method="nullspace")
    assert a.direction == b.direction
    assert a.multipliers == b.multipliers
    assert a.decrement_squared == b.decrement_squared


def test_singular_gram_weighted_squares():
    x, y = sp.symbols("x y")
    Q = sp.Matrix([[1, 0, -1], [0, 0, 0], [-1, 0, 1]])
    terms = weighted_squares(Q, [x*x, x*y, y*y])
    assert sp.expand(sum(w*p*p for w, p in terms)) == sp.expand((x*x-y*y)**2)


def test_coefficient_matching_includes_zero_coefficients():
    x = sp.Symbol("x")
    p = gram_problem(1 + x*x, [x], [1, x], sp.eye(2))
    assert len(p.A) == 3
    assert sp.zeros(2) != p.A[1]  # coefficient of the absent linear term
    with pytest.raises(ValueError):
        gram_problem(1 + x*x, [x], [1, x], sp.Matrix([[1, 1], [1, 1]]))


def test_boundary_only_sos_is_explicitly_unsupported():
    x = sp.Symbol("x")
    with pytest.raises(ValueError, match="strictly positive definite"):
        gram_problem(x*x, [x], [1, x], sp.diag(0, 1))


def test_binary64_destroys_polynomial_coefficient():
    case = large_coefficient_case(20)
    x, y = case.variables
    coefficient = case.polynomial.coeff(x, 2).coeff(y, 2)
    assert coefficient == 1 - 2*10**20
    assert sp.Rational(float(coefficient)) != coefficient


@pytest.mark.parametrize("exponent", [0, 6, 12, 20])
def test_rotated_sos_known_optimum_and_strict_start(exponent):
    case = rotated_large_coefficient_case(exponent)
    M = sp.Integer(10)**exponent
    T = sp.Matrix([[1,2,1], [1,0,-1], [1,-2,1]])
    t = -M + sp.Rational(1,2)
    optimal = T.T * sp.Matrix([[M*M,0,t], [0,0,0], [t,0,1]]) * T
    assert is_psd(case.problem.X0, strict=True)
    assert gram_polynomial(case.problem.X0, case.monomials) == case.polynomial
    assert is_psd(optimal)
    assert gram_polynomial(optimal, case.monomials) == case.polynomial
    assert sp.trace(optimal) == case.optimum
    # All affine Gram matrices form a segment; objective decreases in t.
    assert sp.trace(T.T*sp.Matrix([[0,0,1], [0,-2,0], [1,0,0]])*T) == -8


@pytest.mark.parametrize("exponent", [6, 12])
def test_rotated_sos_optimization_and_expanded_certificate(exponent):
    case = rotated_large_coefficient_case(exponent)
    result = solve(case.problem, "1e-6")
    assert result.certificate.valid
    assert result.certificate.dual_objective <= case.optimum <= result.objective
    assert result.objective-case.optimum <= sp.Rational(1, 10**6)
    terms = weighted_squares(result.X, case.monomials)
    assert all(weight > 0 for weight, _ in terms)
    assert sp.expand(sum(weight*poly**2 for weight, poly in terms)) == case.polynomial
