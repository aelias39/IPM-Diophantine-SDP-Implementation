"""Diagnostics must detect wrong results without changing the solver trajectory."""

from dataclasses import replace
from copy import deepcopy
import json

import pytest
import sympy as sp

from benchmarks.compare_profiles import compare

from benchmarks.profile_solver import (
    IterationAudit, check_newton, decode_exact, exact_text, make_case,
    measure_rounding, root_display, run_pass,
)
from sdp_ipm import IterationLimit, SDPProblem, SolverOptions
from sdp_ipm import solver
from sdp_ipm.instances import TestInstance as Instance
from sdp_ipm.problem import Geometry


def rounding_example():
    p = make_case("sqrt2").problem
    before = sp.Matrix([[1, sp.Rational(1, 1000001)], [sp.Rational(1, 1000001), 2]])
    after = sp.Matrix(p.X0)
    error = sp.trace((before.inv() * (after-before))**2)
    return p, before, after, error


def test_rounding_measurement_records_actual_change_and_exact_error():
    p, before, after, error = rounding_example()
    measured = measure_rounding(p, before, after, error)
    assert measured["changed_entries"] == 2
    assert measured["bits_after"] < measured["bits_before"]
    assert decode_exact(measured["local_error_squared_exact"]) == error
    assert decode_exact(measured["objective_change_exact"]) == -sp.Rational(2, 1000001)


def test_noop_is_not_reported_as_compression():
    p, _, X, _ = rounding_example()
    measured = measure_rounding(p, X, X, 0)
    assert measured["changed_entries"] == 0
    assert measured["bits_before"] == measured["bits_after"]
    assert measured["local_error"] == 0


@pytest.mark.parametrize("corruption", ["reported_error", "equality", "positive_definite", "budget"])
def test_rounding_audit_rejects_wrong_outputs(corruption):
    p, before, after, error = rounding_example()
    if corruption == "reported_error":
        error = 0
    elif corruption == "equality":
        after[0, 0] = 2
    elif corruption == "positive_definite":
        after[0, 1] = after[1, 0] = 2
    else:
        after[0, 1] = after[1, 0] = sp.Rational(1, 2)
        error = sp.trace((before.inv()*(after-before))**2)
    with pytest.raises(ArithmeticError):
        measure_rounding(p, before, after, error)


@pytest.mark.parametrize("corruption", ["direction", "multipliers", "inverse", "decrement"])
def test_newton_equations_detect_corrupted_step(corruption):
    p = make_case("sqrt2").problem
    g, parameter = Geometry(p), sp.Rational(1, 20)
    result = solver.newton_step(g, p.X0, p.C, parameter)
    check_newton(g, p.X0, p.C, parameter, result)
    if corruption == "direction":
        result = replace(result, direction=result.direction + sp.eye(p.n))
    elif corruption == "multipliers":
        result = replace(result, multipliers=result.multipliers + sp.ones(len(g.A), 1))
    elif corruption == "inverse":
        result = replace(result, inverse=sp.eye(p.n))
    else:
        result = replace(result, decrement_squared=result.decrement_squared + 1)
    with pytest.raises(ArithmeticError):
        check_newton(g, p.X0, p.C, parameter, result)


@pytest.mark.parametrize("name", ["sqrt2", "offcenter_trace", "dense_0", "quartic_n3_k0"])
def test_audit_preserves_trajectory_and_restores_functions(name):
    case = make_case(name)
    options = SolverOptions(max_iterations=2)
    baseline = []
    with pytest.raises(IterationLimit):
        solver.solve(case.problem, "1e-6", options=options,
                     callback=lambda info, X: baseline.append((info, X)))
    originals = (solver.newton_step, solver.round_iterate, solver.diophantine)
    seen = []
    with IterationAudit(case) as audit:
        def observe(info, X):
            audit.callback(info, X)
            seen.append((info, X))
        with pytest.raises(IterationLimit):
            solver.solve(case.problem, "1e-6", options=options, callback=observe)
    assert seen == baseline
    assert (solver.newton_step, solver.round_iterate, solver.diophantine) == originals
    assert audit.summary()["completed_iterations"] == 2
    assert audit.newton_checks > 2
    assert audit.coordinate_checks == 2 * len(Geometry(case.problem).basis)
    assert audit.records[0]["phase"] == baseline[0][0].phase


def test_unrounded_audit_does_not_invent_rounding_calls():
    case = make_case("sqrt2")
    with IterationAudit(case, rounding=False) as audit:
        with pytest.raises(IterationLimit):
            solver.solve(case.problem, "1e-6", options=SolverOptions(rounding=False, max_iterations=1),
                         callback=audit.callback)
    assert audit.coordinate_checks == 0
    assert audit.summary()["rounding_changed_matrix"] == 0


def test_large_exact_metrics_roundtrip_without_decimal_conversion():
    value = -sp.Rational(10**6000 + 1, 10**5000 + 3)
    encoded = exact_text(value)
    assert "0x" in encoded
    assert decode_exact(encoded) == value


def test_display_root_does_not_factor_large_rationals():
    value = sp.Rational(10**6000 + 1, 10**6002 + 3)
    assert root_display(value) == pytest.approx(.1)


def constant_case():
    return Instance("constant", SDPProblem(sp.eye(2), [sp.eye(2)], [1], sp.eye(2)/2),
                    sp.S.One, "Immediate exact solution")


def test_success_requires_saved_certificate_recheck(tmp_path):
    record = run_pass(constant_case(), sp.Rational(1, 100), SolverOptions(), "audit", tmp_path)
    assert record["status"] == "certified"
    assert record["iterations"] == 0
    assert json.loads((tmp_path / "matrices.json").read_text()) == []
    assert (tmp_path / "certificate-audit-1.json").exists()


def test_false_success_is_rejected_by_final_audit(tmp_path, monkeypatch):
    case = constant_case()
    genuine = solver.solve(case.problem, "1e-2")
    monkeypatch.setattr(solver, "solve", lambda *a, **kw: replace(genuine, X=2*genuine.X))
    record = run_pass(case, sp.Rational(1, 100), SolverOptions(), "baseline", tmp_path)
    assert record["status"] == "verification_failed"


def test_partial_profile_is_saved_without_success_claim(tmp_path):
    record = run_pass(make_case("sqrt2"), sp.Rational(1, 100),
                      SolverOptions(max_iterations=1), "profile", tmp_path)
    assert record["status"] == "iteration_limit"
    assert record["completed_iterations"] == 1
    assert (tmp_path / "solver.prof").exists()
    assert (tmp_path / "profile.txt").exists()
    assert any(r["function"] == "diophantine" and r["calls"] == 1
               for r in record["profile_functions"])


def comparison_fixture():
    run = dict(mode="baseline", status="certified", solution_sha256="same", iterations=3,
               phase1_iterations=0, phase2_iterations=3, gap_exact="1/100",
               max_stored_iterate_bits=30, peak_observed_matrix_bits=90, wall_seconds=4., cpu_seconds=3.)
    return dict(case="example", tolerance="1/100", matrix_dimension=2, equality_count=1,
                independent_equalities=1, affine_dimension=2, newton_system="constraints", options={},
                python="test", sympy="test", ground_types="test", platform="test", timing_scope="solve",
                passes=[run, dict(run, mode="profile", wall_seconds=100., cpu_seconds=100.)])


def test_comparison_excludes_profiler_overhead_and_does_not_invent_cpu_time():
    before = comparison_fixture()
    after = deepcopy(before)
    after["passes"][0].update(wall_seconds=2., cpu_seconds=1.5)
    row = compare(before, after)
    assert row["wall_speedup"] == row["cpu_speedup"] == 2
    del before["passes"][0]["cpu_seconds"]
    assert "cpu_speedup" not in compare(before, after)


def test_backend_comparison_requires_explicit_opt_in_and_keeps_other_checks():
    before = comparison_fixture()
    after = deepcopy(before)
    after["ground_types"] = "flint"
    with pytest.raises(ValueError, match="ground_types"):
        compare(before, after)
    row = compare(before, after, allow_backend_change=True)
    assert row["before_backend"] == "test" and row["after_backend"] == "flint"
    after["tolerance"] = "1/1000"
    with pytest.raises(ValueError, match="tolerance"):
        compare(before, after, allow_backend_change=True)


@pytest.mark.parametrize("reverse", [False, True])
def test_profile_total_distinguishes_optimizer_and_linear_solve(reverse):
    from benchmarks.profile_solver import profile_stage_times
    functions = [
        {"file": r"C:\work\src\sdp_ipm\solver.py", "function": "solve", "cumulative_seconds": 10.},
        {"file": "/work/src/sdp_ipm/_linalg.py", "function": "solve", "cumulative_seconds": .1},
        {"file": "/work/src/sdp_ipm/solver.py", "function": "newton_step", "cumulative_seconds": 4.},
    ]
    if reverse:
        functions.reverse()
    assert profile_stage_times(functions) == {"solve": 10., "newton_step": 4.}


@pytest.mark.parametrize("corruption", ["status", "solution", "iterations", "settings", "no_baseline"])
def test_comparison_rejects_incomparable_or_uncertified_runs(corruption):
    before = comparison_fixture()
    after = deepcopy(before)
    if corruption == "status":
        after["passes"][0]["status"] = "resource_limit"
    elif corruption == "solution":
        after["passes"][0]["solution_sha256"] = "different"
    elif corruption == "iterations":
        after["passes"][0]["iterations"] += 1
    elif corruption == "settings":
        after["tolerance"] = "1/1000"
    else:
        after["passes"] = after["passes"][1:]
    with pytest.raises(ValueError):
        compare(before, after)
