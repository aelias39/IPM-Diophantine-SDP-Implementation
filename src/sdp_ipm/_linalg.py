"""Internal rational matrix kernels using SymPy's public DomainMatrix API.

Keeping intermediate entries in QQ avoids repeatedly constructing symbolic
Rationals. QQ uses GMP when installed and Python rationals otherwise. Nothing
here uses floating point or changes the solver's mathematical operations.
"""

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def as_qq(matrix):
    return matrix.to_DM(domain=sp.QQ).to_sparse()


def from_flat(entries, shape):
    return DomainMatrix.from_list_flat(entries, shape, sp.QQ).to_sparse()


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
    entries = [p.to_dok() for p in products]
    size = len(entries)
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
