import sympy as sp

from benchmarks.macaulay2 import parse_output, script
from sdp_ipm.sos import large_coefficient_case


def test_real_m2_spacing_and_rational_certificate():
    transcript = """M2_VERSION  1.22
STATUS  SDP solved, primal-dual feasible
RATIONAL_GRAM   true
GRAM    {1, 0, -1/2, 0, 0, 0, -1/2, 0, 1}
M2_EXACT_SOS    true
"""
    row = parse_output(transcript, large_coefficient_case(0))
    assert row["exact_sos"] and row["trace_error"] == "0"
    assert row["macaulay2_version"] == "1.22"


def test_m2_status_is_not_a_certificate():
    # A claimed success and matching polynomial do not establish positivity.
    transcript = """STATUS SDP solved, primal-dual feasible
GRAM {1, 0, 1/2, 0, -2, 0, 1/2, 0, 1}
M2_EXACT_SOS true
"""
    row = parse_output(transcript, large_coefficient_case(0))
    assert row["exact_polynomial_identity"]
    assert not row["exact_psd"] and not row["exact_sos"]


def test_no_gram_is_not_an_infeasibility_proof():
    row = parse_output("STATUS SDP solved, dual infeasible\nNO_GRAM\n", large_coefficient_case(6))
    assert not row["exact_sos"]
    assert "trace_error" not in row


def test_normalized_gram_is_audited_against_original_polynomial():
    case = large_coefficient_case(6)
    normalized = case.problem.X0 / 10**12
    values = ", ".join(str(v) for v in normalized)
    transcript = f"STATUS SDP solved, primal-dual feasible\nGRAM {{{values}}}\n"
    assert not parse_output(transcript, case)["exact_sos"]
    row = parse_output(transcript, case, gram_scale=10**12)
    assert row["exact_sos"]
    # Scalar normalization must also be undone for original-unit objective errors.
    assert sp.Rational(row["trace_error"]) == sp.Rational(1, 2)


def test_reconstruction_failure_is_distinct_from_infeasibility():
    transcript = """rounding failed, returning real solution
STATUS SDP solved, primal-dual feasible
RATIONAL_GRAM false
M2_EXACT_SOS false
"""
    row = parse_output(transcript, large_coefficient_case(6))
    assert row["status"] == "SDP solved, primal-dual feasible"
    assert not row["exact_sos"] and "exact_psd" not in row


def test_control_options_reach_macaulay2():
    code = script(6, True, "CSDP", trace_objective=False, normalize=True, round_tol=20)
    assert "R=QQ[x,y]" in code
    assert "f=f/M^2" in code
    assert "TraceObj=>false,RoundTol=>20" in code
    assert "M*(x+y)^2-(x-y)^2" in code
