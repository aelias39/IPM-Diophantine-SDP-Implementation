"""Validated rational standard-form SDPs: min <C,X>, A(X)=b, X >= 0."""

from dataclasses import dataclass

import sympy as sp

from ._linalg import MatrixForms, as_qq, from_flat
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
        # Fixed native-rational maps avoid scanning/converting each A_i and B_i
        # on every Newton/rounding call. No changing iterate is cached here.
        self._constraints = MatrixForms(self.A, n)
        # The iterate audit must include every ORIGINAL row, even redundant
        # constraints. Batch the same exact checks in one fixed sparse map.
        self._original_constraints = MatrixForms(problem.A, n)
        self._original_rhs = from_flat([sp.QQ.from_sympy(v) for v in problem.b], (len(problem.A), 1))
        self._tangent = MatrixForms(self.basis, n)
        self._gram_inverse = as_qq(self.gram_inverse)
        self._start = as_qq(problem.X0)
        self._rhs = from_flat([sp.QQ.from_sympy(v) for v in self.b], (len(self.A), 1))
        self._norms = tuple(sp.QQ.from_sympy(v) for v in self.basis_norm2)

    def equalities_hold(self, X):
        return self._original_constraints.apply(X) == self._original_rhs

    def adjoint(self, y):
        coefficients = sp.Matrix(len(self.A), 1, list(y))
        return self._constraints.adjoint(as_qq(coefficients)).to_Matrix()

    def _normal_coefficients(self, W):
        return self._gram_inverse * self._constraints.apply(W)

    def normal_coefficients(self, W):
        return self._normal_coefficients(as_qq(W)).to_Matrix()

    def project(self, W):
        return W - self.adjoint(self.normal_coefficients(W))

    def coordinates(self, X):
        return self._coordinates(as_qq(X))

    def _coordinates(self, X):
        values = self._tangent.apply(X - self._start).to_list_flat()
        return tuple(sp.QQ.to_sympy(v / norm2) for v, norm2 in zip(values, self._norms))

    def reconstruct(self, coordinates):
        return self._reconstruct(coordinates).to_Matrix()

    def _reconstruct(self, coordinates):
        values = [sp.QQ.from_sympy(rational(v)) for v in coordinates]
        coefficients = from_flat(values, (len(self.basis), 1))
        return self._start + self._tangent.adjoint(coefficients)

    def original_multipliers(self, y):
        result = sp.zeros(len(self.problem.A), 1)
        for i, value in zip(self.indices, y):
            result[i] = value
        return sp.ImmutableMatrix(result)
