"""Exact coefficient matching and rational weighted SOS certificates.

This layer supports ordinary polynomials over QQ and a caller-supplied strictly
positive definite Gram matrix. It does not find a feasible start or perform facial
reduction for boundary-only SOS representations.
"""

from dataclasses import dataclass

import sympy as sp

from .exact import is_psd, matrix
from .problem import SDPProblem


def gram_polynomial(gram, monomials):
    z = sp.Matrix(monomials)
    if gram.shape != (len(z), len(z)):
        raise ValueError("Gram/basis shape mismatch")
    return sp.expand((z.T * gram * z)[0])


def gram_problem(polynomial, variables, monomials, X0, *, objective=None):
    """Build <A_alpha,Q>=f_alpha for EVERY coefficient, including absent ones.

    Off-diagonal entries appear twice in z.T*Q*z. Each symmetric A entry is
    the coefficient of the corresponding basis product; trace counts it twice.
    Default trace minimization actually exercises the optimizer instead of
    returning the supplied feasibility witness under a zero objective.
    """
    variables, monomials = tuple(variables), tuple(monomials)
    if not variables or not monomials or len(set(monomials)) != len(monomials):
        raise ValueError("Provide variables and a nonempty distinct monomial basis")
    target = sp.Poly(polynomial, *variables, domain=sp.QQ)
    n = len(monomials)
    products = {}
    exponents = set(target.monoms())
    for i in range(n):
        basis_poly = sp.Poly(monomials[i], *variables, domain=sp.QQ)
        if len(basis_poly.terms()) != 1 or basis_poly.terms()[0][1] != 1:
            raise ValueError("Basis elements must be monomials with coefficient one")
        for j in range(i, n):
            product = sp.Poly(monomials[i] * monomials[j], *variables, domain=sp.QQ)
            products[i, j] = product.as_dict()
            exponents.update(product.monoms())
    constraints, rhs = [], []
    for exponent in sorted(exponents, reverse=True):
        A = sp.zeros(n)
        for (i, j), coefficients in products.items():
            A[i, j] = A[j, i] = coefficients.get(exponent, 0)
        constraints.append(A)
        rhs.append(target.coeff_monomial(exponent))
    return SDPProblem(sp.eye(n) if objective is None else objective, constraints, rhs, X0)


def weighted_squares(gram, monomials):
    """Return rational (positive weight, polynomial) pairs via exact elimination.

    Retaining rational weights avoids introducing algebraic square roots. Such
    a representation proves nonnegativity by itself; verify by exact expansion.
    Singular PSD matrices are supported as well as the IPM's PD outputs.
    """
    work = sp.Matrix(matrix(gram, "gram"))
    if len(monomials) != work.rows or not is_psd(work):
        raise ValueError("Expected a PSD Gram matrix matching the monomial basis")
    terms = []
    for k in range(work.rows):
        pivot = work[k, k]
        if pivot == 0:
            continue
        polynomial = monomials[k] + sum((work[k, j] / pivot * monomials[j]
                                         for j in range(k + 1, work.rows)), sp.S.Zero)
        terms.append((pivot, sp.expand(polynomial)))
        for i in range(k + 1, work.rows):
            for j in range(i, work.rows):
                work[i, j] -= work[i, k] * work[k, j] / pivot
                work[j, i] = work[i, j]
    return tuple(terms)


@dataclass(frozen=True)
class SOSCase:
    name: str
    problem: SDPProblem
    optimum: sp.Expr
    description: str
    polynomial: sp.Expr
    variables: tuple
    monomials: tuple


def large_coefficient_case(exponent=12):
    """f_M=(M*x^2-y^2)^2+(x*y)^2, with nontrivial trace optimization.

    In z=(x^2,xy,y^2), Q13=t, Q22=1-2*M-2*t and
    -M <= t <= -M+1/2. The starting t=-M+1/4 is strictly feasible.
    Minimum trace M^2+1 occurs at t=-M+1/2 and Q22=0.
    """
    if isinstance(exponent, bool) or not isinstance(exponent, int) or exponent < 0:
        raise ValueError("exponent must be a nonnegative integer")
    x, y = sp.symbols("x y")
    M = sp.Integer(10)**exponent
    polynomial = sp.expand((M*x*x - y*y)**2 + (x*y)**2)
    monomials = (x*x, x*y, y*y)
    X0 = sp.Matrix([[M*M, 0, -M + sp.Rational(1, 4)],
                    [0, sp.Rational(1, 2), 0],
                    [-M + sp.Rational(1, 4), 0, 1]])
    problem = gram_problem(polynomial, (x, y), monomials, X0)
    return SOSCase(f"sos_{exponent}", problem, M*M+1,
                   f"Binary quartic with M=10^{exponent}; exact minimum Gram trace M^2+1.",
                   polynomial, (x, y), monomials)


def rotated_large_coefficient_case(exponent=6):
    """The same SOS after u=x+y, v=x-y, keeping the standard monomial basis.

    Congruence by T transfers a strict feasible start and the whole Gram segment.
    trace(T.T*Q(t)*T)=6*M**2-4*M+8-8*t is minimized at t=-M+1/2.
    This change of variables makes the numerical formulation much less benign
    for Macaulay2/CSDP; that observation is configuration/version dependent.
    """
    original = large_coefficient_case(exponent)
    x, y = original.variables
    M = sp.Integer(10)**exponent
    T = sp.Matrix([[1, 2, 1], [1, 0, -1], [1, -2, 1]])
    polynomial = sp.expand((M*(x+y)**2-(x-y)**2)**2 + ((x+y)*(x-y))**2)
    problem = gram_problem(polynomial, (x, y), original.monomials,
                           T.T * original.problem.X0 * T)
    return SOSCase(f"rotated_sos_{exponent}", problem, 6*M*M+4*M+4,
                   "Large-coefficient quartic after u=x+y, v=x-y; exact trace optimum.",
                   polynomial, (x, y), original.monomials)
