"""Compare optimized rational kernels with independent symbolic calculations."""

import random

import pytest
import sympy as sp

from sdp_ipm import SDPProblem
from sdp_ipm._linalg import MatrixForms, as_qq, frobenius, from_flat, trace_gram, trace_product
from sdp_ipm.exact import (bit_size, bit_statistics, ceil_sqrt_integer, diophantine,
                           inner, is_psd, sqrt_upper)
from sdp_ipm.problem import Geometry
from sdp_ipm.solver import newton_step, round_iterate


def random_matrix(rng, rows, cols):
    return sp.Matrix(rows, cols, [sp.Rational(rng.randint(-7, 7), rng.randint(1, 19))
                                  for _ in range(rows * cols)])


@pytest.mark.parametrize("shape", [(0, 0), (0, 3), (1, 1), (2, 3), (4, 4)])
def test_products_against_symbolic_matrix_arithmetic(shape):
    rng = random.Random(159)
    for _ in range(10):
        a, b = (random_matrix(rng, *shape) for _ in range(2))
        reference = sum(a[i, j] * b[i, j] for i in range(a.rows) for j in range(a.cols))
        assert inner(a, b) == reference
        assert sp.QQ.to_sympy(frobenius(as_qq(a), as_qq(b))) == reference
        # Rectangular factors are allowed if their product is square.
        assert sp.QQ.to_sympy(trace_product(as_qq(a), as_qq(b.T))) == sp.trace(a * b.T)


def test_trace_uses_transposed_indices_not_frobenius_for_nonsymmetric_factors():
    a = sp.Matrix([[1, 2], [-3, 4]])
    assert sp.trace(a*a) != inner(a, a)
    assert sp.QQ.to_sympy(trace_product(as_qq(a), as_qq(a))) == sp.trace(a*a)


@pytest.mark.parametrize("size", [0, 1, 4])
def test_symmetric_trace_gram_without_symmetric_factors(size):
    rng = random.Random(173)
    products = [random_matrix(rng, 3, 3) for _ in range(size)]
    expected = sp.Matrix(size, size, lambda i, j: sp.trace(products[i] * products[j]))
    assert trace_gram([as_qq(p) for p in products]).to_Matrix() == expected


def test_huge_rationals_sparse_entries_and_shape_errors():
    q = sp.Rational(10**5000 + 1, 10**4999 + 3)
    a = sp.SparseMatrix([[q, 0], [0, -q]])
    assert inner(a, a) == 2*q*q
    assert sp.QQ.to_sympy(trace_product(as_qq(a), as_qq(a))) == 2*q*q
    assert inner(sp.zeros(2), a) == 0
    with pytest.raises(ValueError, match="shape"):
        inner(sp.zeros(2), sp.zeros(3))
    with pytest.raises(ValueError, match="shape"):
        trace_product(as_qq(sp.zeros(2, 3)), as_qq(sp.zeros(2, 3)))


def test_inner_retains_exact_symbolic_and_algebraic_support():
    x = sp.Symbol("x")
    a = sp.Matrix([[sp.sqrt(2), x]])
    assert inner(a, sp.Matrix([[sp.sqrt(2), 3]])) == 2 + 3*x


@pytest.mark.parametrize("constructor", [sp.Matrix, sp.ImmutableMatrix, sp.SparseMatrix])
def test_bit_statistics_match_independent_entry_scan(constructor):
    q = sp.Rational(2**20000 + 1, 2**19999 + 3)
    a = constructor([[0, -q, 1], [-q, sp.Rational(1, 7), 0]])
    entries = list(a)
    expected_size = sum(2 + max(1, abs(int(v.p)).bit_length()) + int(v.q).bit_length()
                        for v in entries)
    expected_max = max(max(abs(int(v.p)).bit_length(), int(v.q).bit_length()) for v in entries)
    assert bit_statistics(a) == bit_statistics(iter(entries)) == (expected_size, expected_max)
    assert bit_size(a) == expected_size
    assert bit_statistics(constructor(0, 1, [])) == bit_statistics([]) == (0, 0)


@pytest.mark.parametrize("seed", range(4))
@pytest.mark.parametrize("last", [0, 1, -1])
def test_psd_rational_congruences_with_tiny_and_zero_pivots(seed, last):
    rng = random.Random(seed)
    T = sp.eye(4)
    for i in range(4):
        for j in range(i):
            T[i, j] = sp.Rational(rng.randint(-7, 7), rng.randint(1, 17))
    tiny = sp.Rational(1, 10**100)
    D = sp.diag(1, tiny, 2, last*tiny)
    # Invertible rational congruence preserves inertia, giving a known oracle
    # even with tiny pivots, rank deficiency, and dense off-diagonal entries.
    A = T * D * T.T
    assert is_psd(A) == (last >= 0)
    assert is_psd(A, strict=True) == (last > 0)


@pytest.mark.parametrize("count", [0, 1, 5])
def test_fixed_forms_and_adjoint_count_offdiagonals_and_handle_empty_maps(count):
    rng = random.Random(182)
    matrices = [random_matrix(rng, 3, 3) for _ in range(count)]
    forms = MatrixForms(matrices, 3)
    W = random_matrix(rng, 3, 3)
    y = sp.Matrix(count, 1, [sp.Rational(i-2, 7) for i in range(count)])
    expected = sp.Matrix(count, 1, [sum(a[i, j]*W[i, j] for i in range(3)
                                       for j in range(3)) for a in matrices])
    assert forms.apply(as_qq(W)).to_Matrix() == expected
    assert forms.adjoint(as_qq(y)).to_Matrix() == sum((v*a for v, a in zip(y, matrices)), sp.zeros(3))
    # Changing W must not reuse old evaluated values.
    W[0, 0] += 1
    assert forms.apply(as_qq(W)).to_Matrix() == expected + sp.Matrix(count, 1, [a[0, 0] for a in matrices])
    assert from_flat([], (0, 1)).shape == (0, 1)


@pytest.mark.parametrize("constraints", [0, 1, 3, 6])
def test_both_newton_systems_satisfy_exact_kkt_with_redundancy(constraints):
    rng = random.Random(190 + constraints)
    T = random_matrix(rng, 3, 3)
    X = T*T.T + sp.eye(3)
    C = random_matrix(rng, 3, 3)
    C += C.T
    # Span all symmetric matrices at count=6; count=0 tests unconstrained work.
    A = []
    for i in range(3):
        for j in range(i, 3):
            a = sp.zeros(3)
            a[i, j] = a[j, i] = 1
            A.append(a)
    A = A[:constraints]
    if A:
        A += [2*A[0]]
    p = SDPProblem(C, A, [sp.trace(a*X) for a in A], X)
    g = Geometry(p)
    eta = sp.Rational(2, 17)
    answers = [newton_step(g, X, C, eta, method=method)
               for method in ("auto", "constraints", "nullspace")]
    for step in answers:
        assert step.direction == step.direction.T
        assert X * step.inverse == sp.eye(3)
        assert all(sp.trace(a * step.direction) == 0 for a in A)
        normal = sum((v*a for v, a in zip(step.multipliers, g.A)), sp.zeros(3))
        assert X.inv()*step.direction*X.inv() + eta*C - X.inv() - normal == sp.zeros(3)
        assert step.decrement_squared == sp.trace((X.inv()*step.direction)**2)
        assert step.direction == answers[0].direction
        assert step.multipliers == answers[0].multipliers
    assert g.adjoint(list(answers[0].multipliers)) == g.adjoint(answers[0].multipliers)


@pytest.mark.parametrize("n", [2, 3])
def test_rounding_matches_unoptimized_symbolic_formula(n):
    p = SDPProblem(sp.eye(n), [sp.eye(n)], [n], sp.eye(n))
    g = Geometry(p)
    coordinates = [sp.Rational((-1)**i*(10**30 + i), 10**34 + 31) for i in range(len(g.basis))]
    X = g.reconstruct(coordinates)
    inv = X.inv()
    bound = sqrt_upper(sum(v*v for v in inv))
    epsilon = min(sp.S.One, 1/(32*bound*ceil_sqrt_integer(len(g.basis))))
    delta = X - p.X0
    values = [sp.trace(delta*B)/sp.trace(B*B) for B in g.basis]
    expected = p.X0 + sum((diophantine(v, epsilon)*B for v, B in zip(values, g.basis)), sp.zeros(n))
    rounded, error = round_iterate(g, X)
    assert rounded == expected
    assert error == sp.trace((inv*(expected-X))**2)
