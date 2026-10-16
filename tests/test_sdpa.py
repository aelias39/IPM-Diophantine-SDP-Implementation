import pytest
import sympy as sp

from sdp_ipm import SDPProblem
from sdp_ipm.sdpa import SDPAScaling, parameter_text, parse_sdpa_result, run_sdpa, write_sdpa


def test_lossless_sdpa_scaling_and_signs(tmp_path):
    p = SDPProblem(sp.diag(sp.Rational(1, 3), sp.Rational(2, 7)), [sp.eye(2)/5],
                   [sp.Rational(1, 5)], sp.eye(2)/2)
    path = tmp_path / "problem.dat-s"
    scaling = write_sdpa(p, path)
    assert scaling == SDPAScaling(21, (5,))
    lines = path.read_text().splitlines()
    assert lines[:4] == ["1", "1", "2", "-1"]
    assert "0 1 1 1 -7" in lines
    assert "0 1 2 2 -6" in lines
    assert "1 1 1 1 -1" in lines
    X, y = parse_sdpa_result("xVec={4.2} xMat={0} yMat={{{0.5,0},{0,0.5}}}", 2, 1, scaling)
    assert X == p.X0
    assert y[0] == 1


@pytest.mark.parametrize("text", ["", "xVec={1 yMat={0}", "xVec={1} yMat={{nan}}",
                                    "xVec={1} yMat={{{1,2},{0,1}}}"])
def test_malformed_results_fail(text):
    with pytest.raises(ValueError):
        parse_sdpa_result(text, 2, 1, SDPAScaling(1, (1,)))


@pytest.mark.parametrize("gmp", [True, False])
def test_parameter_lines_have_labels_for_upstream_scanf(gmp):
    lines = parameter_text(35, 512, gmp=gmp).splitlines()
    assert all(len(line.split()) == 2 for line in lines)
    assert [line.split()[1] for line in lines[-4:]] == ["xPrint", "XPrint", "YPrint", "infPrint"]
    assert (len(lines) == 15) if gmp else (len(lines) == 14)


def test_failed_process_cannot_reuse_stale_output(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from sdp_ipm.instances import suite
    (tmp_path / "result.txt").write_text("xVec={0} yMat={{{1,0},{0,0}}}")
    monkeypatch.setattr("sdp_ipm.sdpa._run_process",
                        lambda *a, **kw: SimpleNamespace(returncode=0, stdout="", stderr=""))
    with pytest.raises(RuntimeError, match="exit 0"):
        run_sdpa(suite()[0].problem, "fake-executable", tmp_path)


def test_sdpa_scale_and_stopping_tolerance_are_explicit():
    lines = parameter_text(65, 512, gmp=True, lambda_star="1e25").splitlines()
    assert lines[1] == "1e-65 epsilonStar"
    assert lines[2] == "1e25 lambdaStar"
    assert lines[9] == "1e-65 epsilonDash"


@pytest.mark.parametrize("value", ["0", "-1", "1/3", "nan"])
def test_invalid_sdpa_initial_scale(value):
    with pytest.raises(ValueError):
        parameter_text(35, 512, gmp=True, lambda_star=value)
