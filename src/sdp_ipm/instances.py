"""Small reproducible problems with independently known optimal values."""

from dataclasses import dataclass

import sympy as sp

from .problem import SDPProblem


@dataclass(frozen=True)
class TestInstance:
    name: str
    problem: SDPProblem
    optimum: sp.Expr
    description: str


def suite():
    identity = sp.eye(2)
    diagonals = [sp.diag(1, 0), sp.diag(0, 1)]
    offdiag = sp.Matrix([[0, 1], [1, 0]])
    tiny = sp.Rational(1, 10**30)
    return [
        TestInstance("trace", SDPProblem(sp.diag(0, 1), [identity], [1], identity / 2),
                     sp.S.Zero, "Trace-one PSD matrix; optimum is its first rank-one projector."),
        TestInstance("sqrt2", SDPProblem(offdiag, diagonals, [1, 2], sp.diag(1, 2)),
                     -2 * sp.sqrt(2), "A non-diagonal problem with irrational optimum -2*sqrt(2)."),
        TestInstance("hidden_gap", SDPProblem(sp.diag(1, 1 + tiny), [identity], [1], identity / 2),
                     sp.S.One, "Binary64 collapses the 1e-30 objective difference."),
        TestInstance("thin", SDPProblem(offdiag * 10**20 / 2, diagonals, [1, sp.Rational(1, 10**40)],
                                        sp.diag(1, sp.Rational(1, 10**40))),
                     -sp.S.One, "Diagonal scales differ by 1e40; optimum X12=-1e-20."),
        TestInstance("near_dependent", SDPProblem(offdiag, [identity, identity + tiny * diagonals[0]],
                                                  [2, 2 + tiny], identity),
                     -sp.Integer(2), "Two independent equalities become identical in binary64."),
    ]


def transformed_trace(seed, n=3):
    """Congruence transformation preserves the analytically known optimum.

    Dense noncommuting input tests cannot pass merely by treating an SDP as an LP.
    """
    import random
    rng = random.Random(seed)
    P = sp.eye(n)
    for i in range(n):
        for j in range(i):
            P[i, j] = rng.randint(-3, 3)
    inv = P.inv()
    costs = sorted(rng.sample(range(-9, 10), n))
    D = sp.diag(*costs)
    C = inv.T * D * inv
    A = inv.T * inv
    X0 = P * P.T / n
    return TestInstance(f"dense_{seed}", SDPProblem(C, [A], [1], X0),
                        sp.Integer(min(costs)), "Dense rational congruence of a trace SDP.")
