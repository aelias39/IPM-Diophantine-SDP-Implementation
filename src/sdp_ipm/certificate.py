"""Independent verification: a certificate needs no trust in the IPM trajectory."""

from dataclasses import dataclass

import sympy as sp

from .exact import inner, is_psd, matrix, rational


@dataclass(frozen=True)
class Certificate:
    primal_feasible: bool
    dual_feasible: bool
    primal_objective: sp.Rational
    dual_objective: sp.Rational
    gap: sp.Rational
    within_tolerance: bool

    @property
    def valid(self):
        return self.primal_feasible and self.dual_feasible and self.within_tolerance


def verify_certificate(problem, X, y, tolerance):
    """Verify A(X)=b, X>=0, C-A*(y)>=0, and 0 <= <C,X>-b'y <= tol."""
    X, tolerance = matrix(X, "X"), rational(tolerance)
    y = tuple(rational(v) for v in y)
    if tolerance <= 0 or X.shape != problem.C.shape or len(y) != len(problem.A):
        raise ValueError("Invalid certificate dimensions or tolerance")
    slack = problem.C - sum((v * a for v, a in zip(y, problem.A)), sp.zeros(problem.n))
    primal = is_psd(X) and all(inner(a, X) == b for a, b in zip(problem.A, problem.b))
    dual = is_psd(slack)
    primal_objective = inner(problem.C, X)
    dual_objective = sum((a * b for a, b in zip(y, problem.b)), sp.S.Zero)
    gap = primal_objective - dual_objective
    return Certificate(primal, dual, primal_objective, dual_objective, gap,
                       bool(0 <= gap <= tolerance))
