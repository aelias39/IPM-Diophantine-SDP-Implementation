"""Mathematical controls and audit failure modes for the n-variable comparison."""

import json
import sys

import pytest
import sympy as sp

from benchmarks.nvar_cases import optimum_gram, quartic_case
from benchmarks.nvar_sos import (audit_gram, check_candidates, macaulay_script,
                                 parse_macaulay, project_gram, run_isolated)
from benchmarks.plot_nvar import group_summary, plot_report
from sdp_ipm.exact import inner, is_psd
from sdp_ipm.sos import gram_polynomial


@pytest.mark.parametrize("n,k", [(2, 0), (3, 0), (4, 0), (5, 0), (3, 3), (4, 6)])
def test_full_basis_strict_start_and_independent_optimum(n, k):
    case = quartic_case(n, k)
    assert case.problem.n == n*(n+1)//2
    assert len(case.problem.A) == sp.binomial(n+3, 4)
    assert is_psd(case.problem.X0, strict=True)
    assert gram_polynomial(case.problem.X0, case.monomials) == case.polynomial
    assert sp.trace(case.problem.X0) > case.optimum
    Q = optimum_gram(case)
    assert audit_gram(case, Q, sp.Rational(1, 10**30))["verified_target"]
    assert Q.rank() == 1
    # Nonnegative cross-monomial diagonal entries prove the lower bound.
    poly = sp.Poly(case.polynomial, *case.variables)
    assert sum(poly.coeff_monomial(x**4) for x in case.variables) == case.optimum


@pytest.mark.parametrize("n,k", [(1, 0), (True, 0), (3, -1), (3, False), (2.5, 0)])
def test_invalid_family_parameters(n, k):
    with pytest.raises(ValueError):
        quartic_case(n, k)


def test_feasible_start_is_not_a_successful_optimization():
    case = quartic_case(3)
    audit = audit_gram(case, case.problem.X0, sp.Rational(1, 1000))
    assert audit["exact_sos"]
    assert not audit["verified_target"]


def test_polynomial_identity_does_not_hide_indefiniteness():
    case = quartic_case(2)
    Q = sp.Matrix([[1, 0, 2], [0, -2, 0], [2, 0, 1]])
    audit = audit_gram(case, Q, sp.Rational(1, 1000))
    assert audit["exact_identity"]
    assert not audit["exact_psd"] and not audit["verified_target"]


def test_projection_restores_all_coefficients_but_does_not_assume_psd():
    case = quartic_case(3, 3)
    Q = case.problem.X0 + sp.ones(case.problem.n)/10**20
    projected = project_gram(case.problem, Q)
    assert gram_polynomial(projected, case.monomials) == case.polynomial
    assert all(inner(A, projected) == b for A, b in zip(case.problem.A, case.problem.b))
    assert not audit_gram(case, projected, sp.Rational(1, 1000))["verified_target"]
    bad_case = quartic_case(2)
    bad = sp.Matrix([[1, 0, 2], [0, -2, 0], [2, 0, 1]])
    assert not audit_gram(bad_case, project_gram(bad_case.problem, bad), sp.S.One)["exact_psd"]


def transcript(Q):
    return "M2_VERSION 1.22\nSTATUS SDP solved\nRATIONAL_GRAM true\n" + "\n".join(
        f"QENTRY {i} {j} {Q[i,j]}" for i in range(Q.rows) for j in range(Q.cols)) + "\n"


def test_m2_parser_supports_more_than_three_monomials():
    case = quartic_case(4, 3)
    Q = optimum_gram(case)
    parsed, metadata = parse_macaulay(transcript(Q), Q.rows)
    assert parsed == Q and metadata["macaulay2_version"] == "1.22"
    code = macaulay_script(case, 12)
    assert "QQ[x0,x1,x2,x3]" in code
    assert 'Solver=>"CSDP",TraceObj=>true,RoundTol=>12' in code
    assert "x0*x3" in code and "x3^2" in code


@pytest.mark.parametrize("mutation", ["duplicate", "missing", "out_of_range", "invalid_number"])
def test_malformed_m2_matrix_rejected(mutation):
    text = transcript(sp.eye(3))
    if mutation == "duplicate":
        text += "QENTRY 0 0 1\n"
    elif mutation == "missing":
        text = text.replace("QENTRY 0 0 1\n", "")
    elif mutation == "out_of_range":
        text = text.replace("QENTRY 0 0 1", "QENTRY 3 0 1")
    else:
        text = text.replace("QENTRY 0 0 1", "QENTRY 0 0 nan")
    with pytest.raises(ValueError):
        parse_macaulay(text, 3)


def test_numerical_m2_status_is_not_an_exact_certificate():
    Q, metadata = parse_macaulay("STATUS SDP solved\nRATIONAL_GRAM false\n", 6)
    assert Q is None and not metadata["rational_gram_returned"]


def test_statistics_exclude_failures_from_success_runtime():
    rows = [{"status": "certified", "verified_target": True, "exact_sos": True, "wall_seconds": 5},
            {"status": "sos_only", "verified_target": False, "exact_sos": True, "wall_seconds": 2},
            {"status": "timeout", "wall_seconds": 60}, {"status": "skipped"}]
    group = group_summary(rows)
    assert group["attempted"] == 3 and group["successes"] == 1 and group["sos_successes"] == 2
    assert group["success_seconds"] == [5] and group["failed_seconds"] == [2, 60]


def test_candidate_recheck_detects_tampering(tmp_path):
    case = quartic_case(2)
    Q = optimum_gram(case)
    directory = tmp_path / "raw"
    directory.mkdir()
    candidate = {"format": "nvar-sos-gram-v1", "nvariables": 2, "scale_exponent": 0,
                 "tolerance": "1e-6", "Q": [[str(v) for v in row] for row in Q.tolist()]}
    candidate_path = directory / "candidate.json"
    candidate_path.write_text(json.dumps(candidate))
    report = tmp_path / "report.json"
    report.write_text(json.dumps({"results": [{"verified_target": True, "raw_directory": "raw",
                                              "nvariables": 2, "scale_exponent": 0, "tolerance": "1e-6"}]}))
    check_candidates(report)
    candidate["Q"][0][0] = "2"
    candidate_path.write_text(json.dumps(candidate))
    with pytest.raises(ValueError, match="Certificate failed"):
        check_candidates(report)


def test_hard_timeout_does_not_reuse_stale_worker_result(tmp_path):
    pytest.importorskip("psutil")
    (tmp_path / "worker-result.json").write_text(json.dumps({"status": "certified", "verified_target": True}))
    row = run_isolated([sys.executable, "-c", "import time; time.sleep(30)"], tmp_path, .2)
    assert row["status"] == "timeout" and not row["verified_target"]
    assert row["wall_seconds"] < 10


def test_hard_timeout_stops_a_solver_child(tmp_path):
    psutil = pytest.importorskip("psutil")
    pid_path = tmp_path / "child.pid"
    code = (
        "import subprocess, sys, time; from pathlib import Path; "
        "child=subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(60)']); "
        "Path(sys.argv[1]).write_text(str(child.pid)); time.sleep(60)"
    )
    row = run_isolated([sys.executable, "-c", code, str(pid_path)], tmp_path, 3)
    assert row["status"] == "timeout"
    assert pid_path.exists()
    pid = int(pid_path.read_text())
    # A terminated POSIX child may remain a zombie until init reaps it.
    assert not psutil.pid_exists(pid) or psutil.Process(pid).status() == psutil.STATUS_ZOMBIE


def test_plot_all_failures_and_skips(tmp_path):
    pytest.importorskip("matplotlib")
    report = {"format": "nvar-sos-benchmark-v1", "settings": {"digits": 6, "repeats": 1, "timeout": 20},
              "results": [{"nvariables": 4, "scale_exponent": 0, "solver": "exact", "status": "timeout",
                           "wall_seconds": 20, "sampled_tree_rss_bytes": 1024**2},
                          {"nvariables": 4, "scale_exponent": 0, "solver": "SDPA-GMP", "status": "skipped"}]}
    path = tmp_path / "report.json"
    path.write_text(json.dumps(report))
    outputs = plot_report(path)
    assert {p.suffix for p in outputs} == {".png", ".svg", ".csv"}
    assert all(p.stat().st_size > 100 for p in outputs)
