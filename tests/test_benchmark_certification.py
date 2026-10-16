import sympy as sp
from benchmarks.run import project_and_certify
from sdp_ipm.instances import suite


def test_projection_recovers_an_exact_certificate_without_known_optimum():
    p = suite()[0].problem
    X = sp.diag(1-sp.Rational(1,1000), sp.Rational(1,1000)) + sp.eye(2)/10**20
    projected, cert = project_and_certify(p, X, sp.Matrix([0]), sp.Rational(1,100))
    assert cert.valid
    assert sp.trace(projected) == 1


def test_projection_cannot_hide_an_indefinite_candidate():
    p = suite()[0].problem
    _, cert = project_and_certify(p, sp.diag(2,-1), sp.Matrix([0]), sp.Rational(1,100))
    assert not cert.valid
