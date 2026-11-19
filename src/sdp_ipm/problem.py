"""Validated rational standard-form SDPs: min <C,X>, A(X)=b, X >= 0."""

from dataclasses import dataclass

import sympy as sp

from .exact import inner, inverse, is_psd, matrix, rational, sqrt_upper


@dataclass(frozen=True, init=False)
class SDPProblem:
    """Exact input with optional, distinct geometric and spectral information.

    r,R are caller-supplied affine-ball assumptions; their containments are not
    verified. rho, when supplied, is checked as X0 >= rho*I. An affine inner
    radius need not be a spectral bound (corrections note, Sections 1 and 5.2).
    None of these optional bounds is needed by the local stopping/rounding rules.
    """

    C: sp.ImmutableMatrix
    A: tuple
    b: sp.ImmutableMatrix
    X0: sp.ImmutableMatrix
    r: sp.Rational | None
    R: sp.Rational | None
    rho: sp.Rational | None

    def __init__(self, C, A, b, X0, *, r=None, R=None, rho=None):
        c, start = matrix(C, "C"), matrix(X0, "X0")
        constraints = tuple(matrix(a, f"A[{i}]") for i, a in enumerate(A))
        rhs = sp.ImmutableMatrix(len(b), 1, [rational(v) for v in b])
        if start.shape != c.shape or any(a.shape != c.shape for a in constraints):
            raise ValueError("All matrices must have the same shape")
        if len(constraints) != len(rhs):
            raise ValueError("A and b must have the same length")
        if any(inner(a, start) != v for a, v in zip(constraints, rhs)):
            raise ValueError("X0 must satisfy every equality exactly")
        if not is_psd(start, strict=True):
            raise ValueError("X0 must be strictly positive definite; no facial reduction is implemented")
        if (r is None) != (R is None):
            raise ValueError("Supply both r and R, or neither")
        if r is not None:
            r, R = rational(r), rational(R)
            if not 0 < r < R:
                raise ValueError("Require 0 < r < R")
        if rho is not None:
            rho = rational(rho)
            if rho <= 0 or not is_psd(start - rho * sp.eye(c.rows)):
                raise ValueError("Require rho > 0 and X0 - rho*I to be PSD")
        for key, value in dict(C=c, A=constraints, b=rhs, X0=start, r=r, R=R, rho=rho).items():
            object.__setattr__(self, key, value)

    @property
    def n(self):
        return self.C.rows


class Geometry:
    """Exact affine geometry from Sections 2.1-2.2, computed only once."""

    def __init__(self, problem):
        self.problem = problem
        n = problem.n
        entries = [(i, j) for i in range(n) for j in range(i, n)]
        # Unscaled upper-triangle coordinates need a factor 2 off the diagonal.
        operator = sp.Matrix(len(problem.A), len(entries),
                             lambda k, l: problem.A[k][entries[l]] *
                             (1 if entries[l][0] == entries[l][1] else 2))
        self.indices = operator.T.rref()[1]
        self.A = tuple(problem.A[i] for i in self.indices)
        self.b = sp.Matrix([problem.b[i] for i in self.indices])
        self.gram = sp.Matrix(len(self.A), len(self.A),
                              lambda i, j: inner(self.A[i], self.A[j]))
        self.gram_inverse = inverse(self.gram) if self.A else sp.zeros(0)
        basis = []
        for vector in operator.nullspace():
            B = sp.zeros(n)
            for (i, j), value in zip(entries, vector):
                B[i, j] = B[j, i] = value
            # Rational orthogonalization, NOT normalization by an irrational sqrt.
            for previous in basis:
                B -= inner(B, previous) / inner(previous, previous) * previous
            B /= sqrt_upper(inner(B, B))
            basis.append(sp.ImmutableMatrix(B))
        self.basis = tuple(basis)
        self.basis_norm2 = tuple(inner(B, B) for B in basis)

    def adjoint(self, y):
        return sum((v * a for v, a in zip(y, self.A)), sp.zeros(self.problem.n))

    def normal_coefficients(self, W):
        if not self.A:
            return sp.zeros(0, 1)
        return self.gram_inverse * sp.Matrix([inner(a, W) for a in self.A])

    def project(self, W):
        return W - self.adjoint(self.normal_coefficients(W))

    def coordinates(self, X):
        delta = X - self.problem.X0
        return tuple(inner(delta, B) / norm2
                     for B, norm2 in zip(self.basis, self.basis_norm2))

    def reconstruct(self, coordinates):
        return self.problem.X0 + sum((v * B for v, B in zip(coordinates, self.basis)),
                                     sp.zeros(self.problem.n))

    def original_multipliers(self, y):
        result = sp.zeros(len(self.problem.A), 1)
        for i, value in zip(self.indices, y):
            result[i] = value
        return sp.ImmutableMatrix(result)
