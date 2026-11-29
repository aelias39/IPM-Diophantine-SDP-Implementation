"""Small exact-arithmetic primitives; no floating point decisions."""

from decimal import Decimal
from fractions import Fraction
from math import isqrt
from numbers import Integral

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from ._linalg import frobenius


def rational(value):
    """Accept exact numbers and decimal/fraction strings, rejecting binary floats.

    Fraction parses strings without evaluating Python or symbolic expressions.
    Explicitly use Rational(float) if that binary value is really intended.
    """
    if isinstance(value, bool):
        raise TypeError("Boolean values are not rational input data")
    if isinstance(value, sp.Rational):
        return value
    if isinstance(value, Integral):
        return sp.Rational(int(value))
    if isinstance(value, (str, Fraction, Decimal)):
        try:
            q = Fraction(value)
            return sp.Rational(q.numerator, q.denominator)
        except (ValueError, ZeroDivisionError, OverflowError) as exc:
            raise ValueError(f"Invalid finite rational: {value!r}") from exc
    raise TypeError("Use integers, Rational, Fraction, Decimal, or strings; no floats/symbols")


def matrix(value, name="matrix"):
    if isinstance(value, sp.MatrixBase):
        result = sp.ImmutableMatrix(value.rows, value.cols, [rational(x) for x in value])
    else:
        try:
            rows = [[rational(x) for x in row] for row in value]
            result = sp.ImmutableMatrix(rows)
        except (TypeError, ValueError) as exc:
            raise type(exc)(f"{name}: {exc}") from exc
    if result.rows == 0 or result.rows != result.cols:
        raise ValueError(f"{name} must be a nonempty square matrix")
    if result != result.T:
        raise ValueError(f"{name} must be symmetric")
    return result


def inner(a, b):
    """Frobenius product (trace(a*b) for symmetric matrices), counting both triangles."""
    if a.shape != b.shape:
        raise ValueError("Inner product shape mismatch")
    # field=True avoids SymPy's speculative QQ->ZZ conversion, whose failure
    # can try to print huge Python rational integers (see inverse below).
    left = a.to_DM(field=True)
    right = left if a is b else b.to_DM(field=True)
    if left.domain in (sp.ZZ, sp.QQ) and right.domain in (sp.ZZ, sp.QQ):
        # Accumulate in the native rational domain and convert only the result.
        left = left.convert_to(sp.QQ)
        right = left if a is b else right.convert_to(sp.QQ)
        return sp.QQ.to_sympy(frobenius(left, right))
    # Analytical tests and callers may also use exact algebraic/symbolic data.
    return sum((x * y for x, y in zip(a.flat(), b.flat())), sp.S.Zero)


def is_psd(a, *, strict=False):
    """Exact Schur-complement PSD/PD test, including singular zero pivots.

    A PSD matrix with a zero diagonal must have a zero corresponding row.
    Testing leading minors alone would incorrectly accept some indefinite matrices.
    """
    if isinstance(a, DomainMatrix):
        # Internal native matrices are already rational. Retain dimension and
        # symmetry validation without rebuilding every entry as a SymPy object.
        if a.domain != sp.QQ or not a.shape[0] or a.shape[0] != a.shape[1]:
            raise ValueError("Expected a nonempty square rational matrix")
        if a != a.transpose():
            raise ValueError("matrix must be symmetric")
        native, n = a, a.shape[0]
    else:
        a = matrix(a)
        native, n = a.to_DM(domain=sp.QQ), a.rows
    # The same Schur complements, using native rational rows to avoid symbolic
    # matrix indexing/conversion for every update. Input validation stays above.
    work = native.to_list()
    for k in range(n):
        pivot = work[k][k]
        if pivot < 0 or (strict and pivot == 0):
            return False
        if pivot == 0:
            if any(work[k][j] != 0 for j in range(k + 1, n)):
                return False
            continue
        for i in range(k + 1, n):
            for j in range(i, n):
                work[i][j] -= work[i][k] * work[k][j] / pivot
                work[j][i] = work[i][j]
    return True


def sqrt_upper(value):
    """Power-of-two rational u with sqrt(value) <= u < 2*sqrt(value).

    The comparisons and exponent selection are exact, even for 10**(-10000).
    """
    value = rational(value)
    if value < 0:
        raise ValueError("Square root bound needs a nonnegative value")
    if value == 0:
        return sp.S.Zero
    exponent = (int(value.p).bit_length() - int(value.q).bit_length()) // 2
    bound = sp.Rational(2) ** exponent
    while bound * bound < value:
        bound *= 2
    while (bound / 2) ** 2 >= value:
        bound /= 2
    return bound


def ceil_sqrt_integer(n):
    return isqrt(n) + (isqrt(n) ** 2 != n)


def inverse(a):
    """Explicit QQ domain avoids SymPy's speculative QQ->ZZ conversion.

    In SymPy 1.14 that conversion formats enormous rationals in an exception,
    which can hit Python's integer-string limit even though no display is needed.
    """
    return a.to_DM(domain=sp.QQ).inv().to_Matrix()


def bit_size(values):
    """Storage proxy: sign + numerator/denominator bits + entry overhead.

    This is not peak RSS, and differs by small constants from the paper's size().
    """
    return bit_statistics(values)[0]


def bit_statistics(values):
    """Return the whole-matrix proxy and largest entry's numerator/denominator bits.

    Read native entries once for a Matrix; other iterables contain SymPy
    rationals as before. Zero entries and both triangles are still counted.
    This also avoids scanning the same matrix twice at each resource check.
    """
    if isinstance(values, (sp.MatrixBase, DomainMatrix)):
        native = (values if isinstance(values, DomainMatrix) else values.to_DM(domain=sp.QQ)).to_list_flat()
        pairs = ((v.numerator, v.denominator) for v in native)
    else:
        pairs = ((v.p, v.q) for v in values)
    size = largest = 0
    for numerator, denominator in pairs:
        numerator_bits = abs(int(numerator)).bit_length()
        denominator_bits = int(denominator).bit_length()
        size += 2 + max(1, numerator_bits) + denominator_bits
        largest = max(largest, numerator_bits, denominator_bits)
    return size, largest


def diophantine(value, epsilon):
    """Theorem 2.1: |value-p/q| < epsilon/q and q <= 1/epsilon.

    Return the first continued-fraction convergent satisfying the strict bound.
    Euclidean division also handles negative rationals without float conversion.
    """
    value, epsilon = rational(value), rational(epsilon)
    if not 0 < epsilon <= 1:
        raise ValueError("Diophantine epsilon must be in (0, 1]")
    numerator, denominator = int(value.p), int(value.q)
    p0, p1, q0, q1 = 0, 1, 1, 0
    while denominator:
        a, remainder = divmod(numerator, denominator)
        p, q = a * p1 + p0, a * q1 + q0
        if abs(value * q - p) < epsilon:
            return sp.Rational(p, q)
        p0, p1, q0, q1 = p1, p, q1, q
        numerator, denominator = denominator, remainder
    raise ArithmeticError("Continued fraction failed to reach its exact input")
