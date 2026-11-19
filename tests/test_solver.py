import pytest
import sympy as sp

from sdp_ipm import (SDPProblem, SolverOptions, solve, verify_certificate,
                     IterationLimit, ResourceLimit)
from sdp_ipm.exact import inner, is_psd
from sdp_ipm.instances import suite, transformed_trace
from sdp_ipm.solver import update_parameter


@pytest.mark.parametrize("case", suite(), ids=lambda case: case.name)
def test_analytical_instances(case):
    tolerance = sp.Rational(1, 10**8) if case.name != "hidden_gap" else sp.Rational(1, 10**35)
    result = solve(case.problem, tolerance)
    assert result.certificate.valid
    assert result.gap <= tolerance
    assert result.certificate.dual_objective <= case.optimum <= result.objective
    assert result.objective - case.optimum <= tolerance
    assert result.history == ()
    assert verify_certificate(case.problem, result.X, result.y, tolerance).valid


def test_noncentral_start_and_iteration_invariants():
    p = SDPProblem(sp.diag(0, 1), [sp.eye(2)], [1], sp.diag(sp.Rational(1, 100), sp.Rational(99, 100)),
                   r=sp.Rational(1, 100), R=2)
    seen = []
    def check(info, X):
        assert is_psd(X, strict=True)
        assert inner(p.A[0], X) == 1
        assert info.decrement_squared <= sp.Rational(1, 256)
        assert info.rounding_error_squared < sp.Rational(1, 1024)
        seen.append(info)
    result = solve(p, "1e-5", options=SolverOptions(keep_history=True), callback=check)
    assert result.phase1_iterations > 0
    assert tuple(seen) == result.history
    for phase in ["centering", "optimization"]:
        params = [i.eta for i in seen if i.phase == phase]
        assert all((b < a if phase == "centering" else b > a) for a, b in zip(params, params[1:]))


@pytest.mark.parametrize("seed", range(4))
def test_dense_congruence_instances(seed):
    case = transformed_trace(seed)
    result = solve(case.problem, "1e-4")
    assert result.certificate.valid
    assert 0 <= result.objective - case.optimum <= sp.Rational(1, 10000)


def test_redundant_equalities_and_constant_offset():
    p = SDPProblem(sp.diag(7, 8), [sp.eye(2), 2*sp.eye(2), sp.zeros(2)], [1, 2, 0], sp.eye(2)/2)
    r = solve(p, "1e-5")
    assert r.certificate.valid
    assert 0 <= r.objective - 7 <= sp.Rational(1, 10**5)
    assert r.y[1] == r.y[2] == 0


@pytest.mark.parametrize("cost", [0, 1, -3, sp.Rational(1, 10**100)])
def test_constant_objective_and_unique_point(cost):
    for p in [SDPProblem(cost * sp.eye(2), [sp.eye(2)], [1], sp.eye(2)/2),
              SDPProblem([[cost]], [[[1]]], [3], [[3]])]:
        r = solve(p, "1e-100")
        assert r.iterations == 0
        assert r.gap == 0
        assert r.certificate.valid


def test_certificate_detects_tampering_and_singular_psd():
    p = suite()[0].problem
    assert verify_certificate(p, sp.diag(1, 0), [0], "1e-5").valid
    assert not verify_certificate(p, sp.diag(2, 0), [0], "1e-5").valid
    assert not verify_certificate(p, sp.diag(1, 0), [1], "1e-5").valid
    assert not verify_certificate(p, sp.Matrix([[1, 1], [1, 0]]), [0], "1e-5").valid
    assert not verify_certificate(p, sp.eye(2)/2, [0], "1e-5").valid


@pytest.mark.parametrize("tol", [0, -1, "0"])
def test_invalid_tolerance(tol):
    with pytest.raises(ValueError):
        solve(suite()[0].problem, tol)


@pytest.mark.parametrize("kwargs", [{"max_iterations": 0}, {"max_iterations": True},
                                   {"max_entry_bits": -1}, {"max_seconds": float("nan")},
                                   {"max_seconds": 0}, {"rounding": "false"}])
def test_bad_options(kwargs):
    with pytest.raises((TypeError, ValueError)):
        SolverOptions(**kwargs)


def test_limits_do_not_return_false_success():
    p = suite()[0].problem
    with pytest.raises(IterationLimit):
        solve(p, "1e-50", options=SolverOptions(max_iterations=2))
    with pytest.raises(ResourceLimit):
        solve(p, options=SolverOptions(max_entry_bits=8))
    with pytest.raises(ResourceLimit):
        solve(p, options=SolverOptions(max_seconds=1e-10))


def test_unbounded_input_exhausts_budget_without_optimality_claim():
    p = SDPProblem([[-1]], [], [], [[1]])
    with pytest.raises(IterationLimit):
        solve(p, options=SolverOptions(max_iterations=3))


def test_float_collapse_is_exactly_demonstrable():
    case = next(c for c in suite() if c.name == "hidden_gap")
    assert float(case.problem.C[0, 0]) == float(case.problem.C[1, 1])
    # The central point is optimal for the float-converted cost, but misses the
    # exact problem's 1e-35 target by four orders of magnitude.
    assert inner(case.problem.C, case.problem.X0) - case.optimum > sp.Rational(1, 10**35)


@pytest.mark.parametrize("increase", [True, False])
def test_compact_parameter_preserves_short_step_bounds(increase):
    for delta in [sp.Rational(1, 8), sp.Rational(1, 24), sp.Rational(1, 80)]:
        for exponent in [-100, -1, 0, 1, 100]:
            value = sp.Rational(10)**exponent * sp.Rational(17, 19)
            updated = update_parameter(value, delta, increase=increase)
            change = (updated/value - 1) * (1 if increase else -1)
            assert delta/2 <= change <= delta
            literal = update_parameter(value, delta, increase=increase, compact=False)
            assert literal == value * (1 + delta if increase else 1 - delta)


def test_literal_parameter_schedule():
    result = solve(suite()[0].problem, "1e-4", options=SolverOptions(compact_parameters=False))
    assert result.certificate.valid


@pytest.mark.slow
@pytest.mark.parametrize("digits", [50, 100])
def test_high_accuracy_irrational_optimum(digits):
    case = next(c for c in suite() if c.name == "sqrt2")
    tolerance = sp.Rational(1, 10**digits)
    r = solve(case.problem, tolerance)
    assert r.certificate.valid
    assert r.certificate.dual_objective <= case.optimum <= r.objective
    assert r.gap <= tolerance
