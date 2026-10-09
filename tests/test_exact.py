from decimal import Decimal
from fractions import Fraction
import random

import pytest
import sympy as sp

from sdp_ipm.exact import diophantine, inner, inverse, is_psd, rational, sqrt_upper


@pytest.mark.parametrize("value", [0, 1, -7, "1/3", "1e-100", Decimal("0.1"), Fraction(2, 7)])
def test_exact_input(value):
    assert isinstance(rational(value), sp.Rational)


@pytest.mark.parametrize("value", [0.1, float("nan"), float("inf"), True, sp.Float("0.1"), sp.sqrt(2), sp.Symbol("x")])
def test_reject_inexact_input(value):
    with pytest.raises(TypeError):
        rational(value)


@pytest.mark.parametrize("value", ["nan", "1/0", "sqrt(2)", "__import__('os')"])
def test_reject_bad_strings(value):
    with pytest.raises(ValueError):
        rational(value)


@pytest.mark.parametrize("exponent", [-10000, -201, -2, 0, 3, 200, 10000])
def test_sqrt_bound_without_float(exponent):
    q = sp.Rational(10) ** exponent * sp.Rational(17, 19)
    u = sqrt_upper(q)
    assert q <= u*u < 4*q


def test_sqrt_special_values():
    assert sqrt_upper(0) == 0
    assert sqrt_upper(4) == 2
    with pytest.raises(ValueError):
        sqrt_upper(-1)


def test_continued_fraction_theorem_randomized():
    rng = random.Random(7382)
    for _ in range(500):
        a = sp.Rational(rng.randint(-10**15, 10**15), rng.randint(1, 10**12))
        epsilon = sp.Rational(1, rng.randint(1, 1000000))
        approx = diophantine(a, epsilon)
        assert abs(a - approx) < epsilon / approx.q
        assert 1 <= approx.q <= 1/epsilon
        assert abs(approx.p) <= sp.ceiling(abs(a)) * approx.q


@pytest.mark.parametrize("a", [0, -1, sp.Rational(-1, 2), sp.Rational(1, 10**100), sp.Rational(10**100 + 1, 7)])
@pytest.mark.parametrize("e", [sp.S.One, sp.Rational(1, 2), sp.Rational(1, 10**120)])
def test_continued_fraction_edges(a, e):
    result = diophantine(a, e)
    assert abs(a - result) < e/result.q
    assert result.q <= 1/e


@pytest.mark.parametrize("e", [0, -1, 2])
def test_bad_rounding_epsilon(e):
    with pytest.raises(ValueError):
        diophantine(1, e)


@pytest.mark.parametrize("a,psd,pd", [
    ([[0, 0], [0, 0]], True, False),
    ([[1, 1], [1, 1]], True, False),
    ([[0, 1], [1, 0]], False, False),
    ([[0, 0, 0], [0, 1, 2], [0, 2, 1]], False, False),
    ([[2, 1], [1, 2]], True, True),
    ([[1, 0], [0, -1]], False, False),
    ([[1, 0], [0, sp.Rational(1, 10**1000)]], True, True),
])
def test_psd_singular_and_indefinite(a, psd, pd):
    assert is_psd(a) == psd
    assert is_psd(a, strict=True) == pd


def test_psd_against_all_principal_minors():
    from itertools import combinations
    rng = random.Random(121)
    for _ in range(100):
        raw = sp.Matrix(3, 3, [rng.randint(-2, 2) for _ in range(9)])
        a = raw + raw.T
        expected = all(a.extract(ids, ids).det() >= 0
                       for size in range(1, 4) for ids in combinations(range(3), size))
        assert is_psd(a) == expected


def test_offdiagonal_inner_product():
    a = sp.Matrix([[0, 3], [3, 0]])
    assert inner(a, a) == 18


def test_huge_inverse_does_not_format_integers():
    a = sp.diag(sp.Rational(1, 10**5000), 3)
    assert inverse(a) * a == sp.eye(2)
