"""Controlled n-variable SOS trace-optimization instances, with exact optima.

These are deliberately structured controls, not difficult SOS discovery problems
or Hilbert-Artin multiplier searches. All solvers use the FULL degree-two basis.
"""

from itertools import combinations_with_replacement

import sympy as sp

from sdp_ipm.sos import SOSCase, gram_problem


def quartic_case(nvariables=3, scale_exponent=0):
    """f=(sum a_i*x_i**2)**2, a_i=10**floor(k*i/(n-1)).

    The diagonal Gram matrix has entries a_i**2 for x_i**2 and 2*a_i*a_j
    for x_i*x_j. It is PD and is provided ONLY to the exact solver.

    Every feasible Gram matrix has Q[x_i**2,x_i**2]=a_i**2, hence
    trace(Q)>=sum a_i**2. The rank-one Gram matrix of sum a_i*x_i**2
    attains this bound. The start has a strictly larger trace. This gives an
    independently provable optimum without consulting any solver's output.

    Boundedness follows by integrating z(x)'Qz(x)=f(x) over the unit sphere:
    the degree-two monomials are linearly independent on the sphere, so their
    moment matrix is PD and bounds trace(Q) for every feasible PSD Q.
    """
    if isinstance(nvariables, bool) or not isinstance(nvariables, int) or nvariables < 2:
        raise ValueError("nvariables must be an integer >= 2")
    if isinstance(scale_exponent, bool) or not isinstance(scale_exponent, int) or scale_exponent < 0:
        raise ValueError("scale_exponent must be a nonnegative integer")
    variables = sp.symbols(f"x0:{nvariables}")
    weights = tuple(sp.Integer(10)**(scale_exponent*i//(nvariables-1))
                    for i in range(nvariables))
    pairs = tuple(combinations_with_replacement(range(nvariables), 2))
    basis = tuple(variables[i]*variables[j] for i, j in pairs)
    start = sp.diag(*(weights[i]*weights[j]*(1 if i == j else 2) for i, j in pairs))
    f = sp.expand(sum(a*x*x for a, x in zip(weights, variables))**2)
    problem = gram_problem(f, variables, basis, start)
    return SOSCase(f"quartic_n{nvariables}_k{scale_exponent}", problem,
                   sum(a*a for a in weights),
                   "Structured quartic; full quadratic basis; supplied PD start; trace minimization.",
                   f, variables, basis)


def optimum_gram(case):
    """Independent upper-bound witness for tests; never given to a solver."""
    q = sp.Poly(case.polynomial, *case.variables)
    vector = sp.Matrix([sp.sqrt(q.coeff_monomial(z*z)) if len(z.free_symbols) == 1 else 0
                        for z in case.monomials])
    return vector*vector.T
