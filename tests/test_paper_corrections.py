"""Independent counterexamples and invariants from the supplied corrections note.

Section numbers refer to de_klerk_vallentin_exact_arithmetic_corrections.pdf,
not an author-issued erratum. Algebraic values below are analytical test oracles;
the optimizer itself still receives only rational input.
"""

import pytest
import sympy as sp

from sdp_ipm import SDPProblem, SolverOptions, solve, IterationLimit, SolverError
from sdp_ipm.exact import inner, is_psd, sqrt_upper
from sdp_ipm.problem import Geometry
from sdp_ipm.solver import newton_step, round_iterate, update_parameter


def thin_affine_problem(**bounds):
    A = [sp.diag(1, 0, 0), sp.diag(0, 1, 1)]
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        a = sp.zeros(3)
        a[i, j] = a[j, i] = 1
        A.append(a)
    return SDPProblem(sp.diag(0, 1, -1), A, [sp.Rational(1, 100), 2, 0, 0, 0],
                      sp.diag(sp.Rational(1, 100), 1, 1), **bounds)


def test_affine_radius_is_not_a_spectral_bound_and_problem_solves():
    # Sections 1, 5.2: all feasible points are X0+s*direction, |s|<=1.
    # Its relative inradius is sqrt(2), despite lambda_min(X0)=1/100.
    p = thin_affine_problem(r=1, R=2, rho="1/100")
    direction = sp.diag(0, 1, -1)
    assert len(Geometry(p).basis) == 1
    assert inner(direction, direction) == 2
    assert is_psd(p.X0 + direction) and is_psd(p.X0 - direction)
    assert not is_psd(p.X0 - p.r * sp.eye(3))
    assert is_psd(p.X0 - p.rho * sp.eye(3))
    result = solve(p, "1e-4")
    assert result.certificate.valid
    assert 0 <= result.objective - (-2) <= sp.Rational(1, 10000)


@pytest.mark.parametrize("rho", [0, -1, "1/99", "2"])
def test_invalid_spectral_bounds_are_rejected_separately(rho):
    with pytest.raises(ValueError, match="rho"):
        thin_affine_problem(r=1, R=2, rho=rho)


def test_spectral_bound_can_be_derived_without_affine_radii():
    # Section 5.3: reciprocal of a rational upper bound on ||X0^-1||_F.
    p = thin_affine_problem()
    inv = p.X0.inv()
    rho = 1 / sqrt_upper(inner(inv, inv))
    bounded = thin_affine_problem(rho=rho)
    assert bounded.r is None and bounded.R is None
    assert 0 < rho <= sp.Rational(1, 100)
    assert is_psd(p.X0 - rho * sp.eye(3))


def test_relative_interior_does_not_replace_strict_feasibility():
    p = thin_affine_problem()
    # Same one-dimensional relative ball, now on a proper face of the PSD cone.
    with pytest.raises(ValueError, match="strictly positive definite"):
        SDPProblem(p.C, p.A, [0, 2, 0, 0, 0], sp.diag(0, 1, 1), r=1, R=2)


def test_determinant_normalization_is_not_implied_by_dual_feasibility():
    # Section 5.1: tr(X)=1, C=diag(1/10,-1/10), y=-1/5.
    C = sp.diag(sp.Rational(1, 10), -sp.Rational(1, 10))
    S0 = C + sp.Rational(1, 5) * sp.eye(2)
    assert is_psd(S0, strict=True)
    assert S0 == C - (-sp.Rational(1, 5)) * sp.eye(2)
    assert S0.det() == sp.Rational(3, 100) < 1


def test_lemma_five_one_counterexample_even_when_determinant_exceeds_one():
    # Section 5.2: an explicit central pair at t=1. Its frozen coordinate
    # forces S11=100; the paper's claimed upper bound is strictly below 28.08.
    p = thin_affine_problem(r=1, R=2)
    phi = (1 + sp.sqrt(5)) / 2
    X = sp.diag(sp.Rational(1, 100), 2 - phi, phi)
    S = sp.diag(100, 1 + phi, phi - 1)
    y = sp.Matrix([-100, -phi, 0, 0, 0])
    assert all(v > 0 for v in X.diagonal())
    assert all(v > 0 for v in S.diagonal())
    assert sp.simplify(X * S) == sp.eye(3)
    assert p.C - sum((v*a for v, a in zip(y, p.A)), sp.zeros(3)) == S
    assert all(inner(a, X) == b for a, b in zip(p.A, p.b))
    S0 = p.C + 2*sp.eye(3)
    assert S0.det() == 6
    assert inner(p.X0, S0) == sp.Rational(201, 50)
    # sqrt(3)<2 and 1/(1-1/e)<2 give a rational strict upper bound.
    claimed_upper = 4 * (inner(p.X0, S0) + 3)
    assert claimed_upper == sp.Rational(702, 25) < S[0, 0]


def test_equation_ten_and_fourteen_range_bounds_have_wrong_scaling():
    # Section 4.1: X(x)=diag(1+x,1-x), objective x; f''(0)=2.
    a2, W = sp.Rational(1, 2), sp.Integer(2)
    defining_eta2 = 1 / (144*a2)
    assert defining_eta2 < (W/12)**2
    assert defining_eta2 >= (1/(6*W))**2
    # The original (14) prints r*||C||_F/6, NOT 1/(6*r*||C||_F).
    # Scaling C by 2 already contradicts that lower bound at r=1.
    scaled_a2 = 4*a2
    assert 1 / (144*scaled_a2) < (sp.Rational(1, 6)**2) * 2


@pytest.mark.parametrize("exponent", [-20, 0, 20])
def test_phase_two_initialization_tracks_reciprocal_objective_scale(exponent):
    scale = sp.Rational(10)**exponent
    C = scale * sp.diag(sp.Rational(1, 2), -sp.Rational(1, 2))
    p = SDPProblem(C, [sp.eye(2)], [2], sp.eye(2))
    seen = []
    with pytest.raises(IterationLimit):
        solve(p, scale/10**6, options=SolverOptions(max_iterations=1),
              callback=lambda info, X: seen.append(info))
    assert seen[0].phase == "optimization"
    eta = seen[0].eta
    # Independent one-variable Hessian gives a^2=scale^2/2. A bound U_C
    # within a factor two puts eta*a between 1/24 and 1/12.
    scaled_norm2 = eta**2 * scale**2 / 2
    assert sp.Rational(1, 576) < scaled_norm2 <= sp.Rational(1, 144)


@pytest.mark.parametrize("parameter", [sp.Rational(1, 100), sp.S.One, sp.Integer(100)])
def test_replacement_central_path_bound_on_known_rational_pairs(parameter):
    # Section 5.3: manufacture exact central pairs; tr(X)=1 gives R=2.
    X0, X = sp.diag(sp.Rational(1, 4), sp.Rational(3, 4)), sp.diag(sp.Rational(1, 3), sp.Rational(2, 3))
    S = X.inv() / parameter
    D = S - 7*sp.eye(2)  # y=-7, including a normal objective component.
    rho, R = sp.Rational(1, 4), sp.Integer(2)
    assert X*S == sp.eye(2)/parameter
    # The trace identity is the proof's key step; no determinant condition.
    assert inner(X0, S) == inner(D, X0-X) + 2/parameter
    bound = (R*sqrt_upper(inner(D, D)) + 2/parameter) / rho
    assert inner(S, S) <= bound**2
    assert is_psd(parameter*bound*sp.eye(2) - X.inv())


@pytest.mark.parametrize("bad_coordinate", [sp.Rational(1, 32), sp.Rational(2, 63), sp.Rational(1, 16)])
def test_rounding_guard_is_strict_and_uses_the_unrounded_point(monkeypatch, bad_coordinate):
    # Only X11 is free, so the local norm at I is just |delta X11|.
    # For delta=2/63 the norm at the ROUNDED point is 2/65<1/32, which
    # would wrongly pass. The old <=1/16 check would also accept these errors.
    p = SDPProblem(sp.eye(2), [sp.diag(0, 1), sp.Matrix([[0, 1], [1, 0]])],
                   [1, 0], sp.eye(2))
    monkeypatch.setattr("sdp_ipm.solver.diophantine", lambda value, epsilon: bad_coordinate)
    with pytest.raises(SolverError, match="1/1024"):
        round_iterate(Geometry(p), p.X0)


def test_two_newton_steps_and_rounding_give_stronger_centrality():
    p = SDPProblem(sp.diag(1, -1), [sp.eye(2)], [2], sp.eye(2))
    g, X, t = Geometry(p), p.X0, sp.Rational(1, 8)
    first = newton_step(g, X, p.C, t)
    assert first.decrement_squared <= sp.Rational(1, 16)
    Y1 = X + first.direction
    second = newton_step(g, Y1, p.C, t)
    assert second.decrement_squared <= sp.Rational(1, 81)
    Y = Y1 + second.direction
    assert newton_step(g, Y, p.C, t).decrement_squared <= sp.Rational(1, 4096)
    Z, error2 = round_iterate(g, Y)
    measured = sp.trace((Y.inv()*(Z-Y))**2)
    assert measured == error2 < sp.Rational(1, 1024)
    a = sp.Rational(1, 32)
    bound = sp.Rational(1, 64)/(1-a) + a/(1-a)**2
    assert bound == sp.Rational(95, 1922) < sp.Rational(1, 16)
    assert newton_step(g, Z, p.C, t).decrement_squared <= bound**2


def test_final_dual_uses_current_parameter_and_original_objective():
    # Sections 6.2 and 8: catch stale multipliers, missing division by eta,
    # loss of a normal objective component, or incorrect redundant-row mapping.
    p = SDPProblem(sp.diag(7, 8), [sp.eye(2), 2*sp.eye(2), sp.zeros(2)],
                   [1, 2, 0], sp.eye(2)/2)
    result = solve(p, "1e-3", options=SolverOptions(keep_history=True))
    delta = sp.Rational(1, 16)
    eta = update_parameter(result.history[-1].eta, delta, increase=True)
    X = result.X
    # Independent scalar Schur system for tr(X)=1 at the FINAL X and eta.
    z = (eta*sp.trace(X*p.C*X) - 1) / sp.trace(X*X)
    assert result.y == sp.Matrix([z/eta, 0, 0])
    assert result.S == p.C - (z/eta)*sp.eye(2)
    assert result.certificate.valid
    assert result.gap == inner(X, result.S) <= 5*p.n/(4*eta)
    assert 0 <= result.objective - 7 <= sp.Rational(1, 1000)
