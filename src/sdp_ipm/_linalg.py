"""Internal rational matrix kernels using SymPy's public DomainMatrix API.

Keeping intermediate entries in QQ avoids repeatedly constructing symbolic
Rationals. QQ uses FLINT, GMP, or Python rationals according to SymPy's selected
backend. Nothing here uses floating point or changes the mathematical operations.
"""

import sympy as sp
from sympy.external.gmpy import GROUND_TYPES
from sympy.polys.matrices import DomainMatrix


def as_qq(matrix):
    if isinstance(matrix, DomainMatrix):
        if matrix.domain != sp.QQ:
            if matrix.domain != sp.ZZ:
                raise ValueError("Expected an exact rational matrix domain")
            return native_format(matrix.convert_to(sp.QQ))
        return matrix
    return native_format(matrix.to_DM(domain=sp.QQ))


def native_format(matrix):
    # Dense QQ matrices dispatch whole operations to FLINT when available.
    # Keep the sparse implementation for the GMP/Python scalar backends.
    return matrix.to_dense() if GROUND_TYPES == "flint" else matrix.to_sparse()


def from_flat(entries, shape):
    return native_format(DomainMatrix.from_list_flat(entries, shape, sp.QQ))


def symbolic(matrix):
    """Convert only at public API, callback, and independent-audit boundaries."""
    return matrix.to_Matrix() if isinstance(matrix, DomainMatrix) else matrix


class ExactFactorization:
    """Solve A x = b exactly, without constructing A^-1.

    Cache LU factors for the scalar backends. FLINT supplies its own compiled
    exact solve (including denominator clearing/modular algorithms); its public
    interface does not expose reusable LU factors, so retain A in that case.
    """

    def __init__(self, a):
        if a.shape[0] != a.shape[1]:
            raise ValueError("Exact factorization requires a square matrix")
        self.a = a
        if GROUND_TYPES != "flint":
            lower, upper, self.swaps = a.lu()
            self.lower, self.upper = lower.to_list(), upper.to_list()
            if any(self.upper[i][i] == 0 for i in range(a.shape[0])):
                raise ValueError("Singular exact linear system")

    def solve(self, rhs):
        n, columns = rhs.shape
        if n != self.a.shape[0]:
            raise ValueError("Exact solve RHS shape mismatch")
        if not n:
            return from_flat([], (0, columns))
        if GROUND_TYPES == "flint":
            return self.a.lu_solve(rhs)
        result = rhs.to_list()
        for i, j in self.swaps:
            result[i], result[j] = result[j], result[i]
        for i in range(n):
            for j in range(i):
                value = self.lower[i][j]
                if value:
                    for k in range(columns):
                        result[i][k] -= value * result[j][k]
        for i in range(n - 1, -1, -1):
            for j in range(i + 1, n):
                value = self.upper[i][j]
                if value:
                    for k in range(columns):
                        result[i][k] -= value * result[j][k]
            for k in range(columns):
                result[i][k] /= self.upper[i][i]
        return from_flat([v for row in result for v in row], (n, columns))


def reshape(matrix, shape):
    return from_flat(matrix.to_list_flat(), shape)


def frobenius(a, b):
    """Native scalar sum A_ij B_ij, including both off-diagonal triangles."""
    if a.shape != b.shape:
        raise ValueError("Inner product shape mismatch")
    left = a.to_dok()
    right = left if a is b else b.to_dok()
    if len(left) > len(right):
        left, right = right, left
    return sum((value * right[key] for key, value in left.items() if key in right), sp.QQ.zero)


def trace_product(a, b):
    """Native scalar tr(AB) = sum A_ij B_ji; A and B need not be symmetric.

    Only the trace is needed in the IPM Hessian/local norm. This takes O(n^2)
    scalar products rather than constructing every entry of an n-by-n product.
    """
    if a.shape != b.shape[::-1]:
        raise ValueError("Trace product shape mismatch")
    left = a.to_dok()
    right = left if a is b else b.to_dok()
    return sum((value * right[j, i] for (i, j), value in left.items()
                if (j, i) in right), sp.QQ.zero)


def trace_gram(products):
    """H_ij = tr(P_i P_j), forming only one triangle of the symmetric H.

    P_i = X^-1 B_i (or X A_i) is generally NOT symmetric. Cache its native
    entries once, and transpose the indices of the second factor explicitly.
    """
    size = len(products)
    if GROUND_TYPES == "flint" and size:
        # One compiled product evaluates all tr(P_i P_j), including the
        # transposed indices needed for nonsymmetric P_i. This trades the
        # scalar backend's triangular loop for native dense matrix arithmetic.
        width = products[0].shape[0] * products[0].shape[1]
        left = from_flat([v for p in products for v in p.to_list_flat()], (size, width))
        right = from_flat([v for p in products for v in p.transpose().to_list_flat()], (size, width))
        return left * right.transpose()
    entries = [p.to_dok() for p in products]
    values = [sp.QQ.zero] * (size * size)
    for i, left in enumerate(entries):
        for j in range(i, size):
            right = entries[j]
            value = sum((v * right[c, r] for (r, c), v in left.items()
                         if (c, r) in right), sp.QQ.zero)
            values[i * size + j] = values[j * size + i] = value
    return from_flat(values, (size, size))


class MatrixForms:
    """Cache fixed matrices as a sparse map on row-major matrix entries.

    apply(W) gives all Frobenius products at once; adjoint(y) gives sum y_i A_i.
    Both count every matrix entry, so off-diagonal factors remain correct.
    The cache belongs to one Geometry, not to a global history of iterates.
    """

    def __init__(self, matrices, n):
        self.n = n
        self.matrices = tuple(as_qq(a) for a in matrices)
        self.operator = from_flat([v for a in self.matrices for v in a.to_list_flat()],
                                  (len(matrices), n * n))
        self.transpose = self.operator.transpose()

    def apply(self, matrix):
        if matrix.shape != (self.n, self.n):
            raise ValueError("Matrix forms shape mismatch")
        return self.operator * reshape(matrix, (self.n * self.n, 1))

    def adjoint(self, coefficients):
        return reshape(self.transpose * coefficients, (self.n, self.n))
