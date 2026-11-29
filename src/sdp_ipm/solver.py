"""Two-phase exact short-step IPM with continued-fraction compression.

Based on de Klerk & Vallentin, arXiv:1507.03549v2, Sections 2-6 and
Algorithms 2-3. "Corrections note" below refers to the user-supplied
de_klerk_vallentin_exact_arithmetic_corrections.pdf, audited in README and
benchmarks/REPORT.md. It is an independent analysis, not an author-issued erratum.
We use local rounding instead of the unsupported global constants (15)-(17);
the invariant/termination argument is not a full Turing bit-complexity proof.
"""

from dataclasses import dataclass
from time import perf_counter
from typing import Callable

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from ._linalg import (ExactFactorization, as_qq, frobenius, from_flat, symbolic,
                      trace_gram, trace_product)
from .certificate import Certificate, verify_certificate
from .exact import (bit_size, bit_statistics, ceil_sqrt_integer, diophantine, inner,
                    inverse, is_psd, rational, sqrt_upper)
from .problem import Geometry, SDPProblem


class SolverError(RuntimeError):
    """An invariant failed: do not interpret the current iterate as a solution."""


class IterationLimit(SolverError):
    pass


class ResourceLimit(SolverError):
    pass


@dataclass(frozen=True)
class SolverOptions:
    max_iterations: int = 20000
    max_seconds: float | None = None
    max_entry_bits: int = 1000000
    rounding: bool = True
    compact_parameters: bool = True
    keep_history: bool = False

    def __post_init__(self):
        for name in ("max_iterations", "max_entry_bits"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
                raise ValueError(f"{name} must be a positive integer")
        if self.max_seconds is not None:
            import math
            if not math.isfinite(self.max_seconds) or self.max_seconds <= 0:
                raise ValueError("max_seconds must be positive and finite")
        if any(not isinstance(v, bool) for v in
               (self.rounding, self.keep_history, self.compact_parameters)):
            raise TypeError("rounding, compact_parameters, and keep_history must be booleans")


@dataclass(frozen=True)
class IterationInfo:
    """Norms use the current parameter; rounding error is measured before rounding.

    bits_before/after_rounding describe the whole matrix's storage proxy, not
    the largest entry. eta denotes nu during centering and eta in optimization.
    """

    iteration: int
    phase: str
    eta: sp.Rational
    decrement_squared: sp.Rational
    rounding_error_squared: sp.Rational
    bits_before_rounding: int
    bits_after_rounding: int


@dataclass(frozen=True)
class SolverResult:
    X: sp.ImmutableMatrix
    y: sp.ImmutableMatrix
    S: sp.ImmutableMatrix
    certificate: Certificate
    iterations: int
    phase1_iterations: int
    phase2_iterations: int
    peak_observed_matrix_bits: int
    max_stored_iterate_bits: int
    elapsed_seconds: float
    history: tuple[IterationInfo, ...]

    @property
    def objective(self):
        return self.certificate.primal_objective

    @property
    def gap(self):
        return self.certificate.gap


@dataclass(frozen=True)
class NewtonStep:
    direction: sp.MatrixBase | DomainMatrix
    multipliers: sp.MatrixBase | DomainMatrix
    inverse: sp.MatrixBase | DomainMatrix
    decrement_squared: sp.Rational


class _NewtonWorkspace:
    """Matrix-only data for ONE immutable internal iterate, never a history.

    A new barrier parameter changes the RHS, not X^-1 or the Newton system.
    Reusing these between the post-rounding check and the next short step is
    exact. Public mutable Matrix calls always construct a fresh workspace.
    """

    def __init__(self, geometry, X, method):
        self.geometry, self.X, self.method = geometry, X, method
        self.prepared = False

    def prepare(self):
        if self.prepared:
            return
        geometry, X, method = self.geometry, self.X, self.method
        self.inverse = X.inv()
        self.kernel = method == "nullspace" or (method == "auto" and len(geometry.basis) < len(geometry.A))
        self.factor = None
        if self.kernel and geometry.basis:
            products = [self.inverse * basis for basis in geometry._tangent.matrices]
            self.factor = ExactFactorization(trace_gram(products))
        elif not self.kernel and geometry.A:
            self.factor = ExactFactorization(trace_gram([X * a for a in geometry._constraints.matrices]))
        self.prepared = True


def newton_step(geometry, X, C, eta, *, method="auto", _workspace=None):
    """Equations (6)-(7); for eta>0, multipliers are z=eta*y, not the dual y.

    The same exact systems are solved directly, without forming their inverse.
    Native internal inputs return native matrices; public Matrix inputs retain
    the original Matrix API. The private workspace is confined to solve().
    Corrections note Section 6: eta*S = X^-1 - X^-1*N*X^-1. Keeping the original
    C retains its normal component in z, even when the direction is tangent.
    """
    if method not in ("auto", "constraints", "nullspace"):
        raise ValueError("Unknown Newton linear system")
    native = isinstance(X, DomainMatrix)
    X, C = as_qq(X), as_qq(C)
    eta = sp.QQ.from_sympy(rational(eta))
    work = _workspace or _NewtonWorkspace(geometry, X, method)
    if work.X is not X or work.geometry is not geometry or work.method != method:
        raise ValueError("Newton workspace does not belong to this iterate/system")
    # Include preparation in the profiled Newton stage. Only matrix-only data
    # are reused; a different eta or C always produces a newly solved RHS.
    work.prepare()
    Xinv, n = work.inverse, X.shape[0]
    if work.kernel and geometry.basis:
        residual = C.scalarmul(eta) - Xinv
        gradient = geometry._tangent.apply(residual)
        coordinates = -work.factor.solve(gradient)
        direction = geometry._tangent.adjoint(coordinates)
        multipliers = geometry._normal_coefficients(residual + Xinv * direction * Xinv)
    elif work.kernel:
        direction = from_flat([sp.QQ.zero] * (n*n), (n, n))
        multipliers = geometry._normal_coefficients(C.scalarmul(eta) - Xinv)
    elif geometry.A:
        XCX = X * C * X
        v = geometry._constraints.apply(XCX).scalarmul(eta) - geometry._rhs
        multipliers = work.factor.solve(v)
        direction = X * geometry._constraints.adjoint(multipliers) * X + X - XCX.scalarmul(eta)
    else:
        multipliers = from_flat([], (0, 1))
        direction = X - (X * C * X).scalarmul(eta)
    product = Xinv * direction
    decrement = trace_product(product, product)
    if decrement < 0:
        raise SolverError("Negative squared local norm")
    convert = (lambda a: a) if native else symbolic
    return NewtonStep(convert(direction), convert(multipliers), convert(Xinv), sp.QQ.to_sympy(decrement))


def round_iterate(geometry, X):
    """Section 6's local perturbation condition, checked with rational arithmetic.

    Orthogonal ||B_i||_F<=1 gives ||sum e_i B_i||_F <= ||e||_2.
    With u >= ||X^-1||_F and s >= sqrt(d), coordinate error <1/(32*u*s)
    implies ||Delta X||_X < 1/32 (stronger than the paper's 1/16).
    Continued fractions control denominators; affine reconstruction preserves A(X).
    X is the unrounded point AFTER both Newton steps (note Sections 7.1-7.2).
    The strict 1/32 budget is stronger than the paper's 1/16 budget and yields
    the stronger post-rounding centrality used for phase-I termination.
    """
    native = isinstance(X, DomainMatrix)
    d = len(geometry.basis)
    if not d:
        return X, sp.S.Zero
    Xq = as_qq(X)
    Xinv = Xq.inv()
    u = sqrt_upper(sp.QQ.to_sympy(frobenius(Xinv, Xinv)))
    error = min(sp.S.One, 1 / (32 * u * ceil_sqrt_integer(d)))
    coordinates = [diophantine(v, error) for v in geometry._coordinates(Xq)]
    rounded_q = geometry._reconstruct(coordinates)
    product = Xinv * (rounded_q - Xq)
    error2 = sp.QQ.to_sympy(trace_product(product, product))
    rounded = rounded_q if native else rounded_q.to_Matrix()
    if not 0 <= error2 < sp.Rational(1, 1024):
        raise SolverError("Rounding must have squared local error < 1/1024")
    if not is_psd(rounded, strict=True):
        raise SolverError("Rounding lost positive definiteness")
    return rounded, error2


def update_parameter(value, delta, *, increase, compact=True):
    """A rational short-step update; optionally compress eta/nu as well as X.

    Round toward the old value on a grid with spacing < target*delta/4.
    The actual relative change is between delta/2 and delta, so it respects
    the same centrality bound and loses at most a factor two in step count.
    This engineering extension avoids denominator growth from repeated powers
    of (1 +/- delta). compact=False uses the literal rational multiplication.
    Both ends of the progress interval are needed (corrections note Section 7.3).
    """
    target = value * (1 + delta if increase else 1 - delta)
    if not compact:
        return target
    unit = sqrt_upper(target * target) * delta / 8
    ratio = target / unit
    count = (int(ratio.p) // int(ratio.q) if increase
             else -(-int(ratio.p) // int(ratio.q)))
    updated = count * unit
    change = (updated / value - 1) * (1 if increase else -1)
    if not delta / 2 <= change <= delta:
        raise SolverError("Parameter compression violated the short-step progress bounds")
    return updated


def solve(problem: SDPProblem, tolerance="1e-20", *, options=None,
          callback: Callable[[IterationInfo, sp.ImmutableMatrix], None] | None = None):
    """Return an exact certificate with *absolute* objective gap <= tolerance.

    Requires a bounded strictly feasible rational SDP. This is not a Phase-I
    feasibility finder. Optional r,R are caller assumptions about affine balls;
    optional rho is a separately checked spectral bound. The solver uses none of
    them for its exact local transition/stopping tests (corrections note Section 8).
    Limits are cooperative between exact operations, not hard memory/time quotas.
    """
    tolerance = rational(tolerance)
    if tolerance <= 0:
        raise ValueError("tolerance must be positive")
    options = SolverOptions() if options is None else options
    if not isinstance(options, SolverOptions):
        raise TypeError("options must be SolverOptions")
    started = perf_counter()
    geometry = Geometry(problem)
    X = as_qq(problem.X0)
    cost = as_qq(problem.C)
    zero_cost = from_flat([sp.QQ.zero] * (problem.n**2), (problem.n, problem.n))
    workspace = None
    counts = {"centering": 0, "optimization": 0}
    history = []
    peak_bits = stored_bits = bit_size(X)

    def observe(W):
        nonlocal peak_bits
        size, largest = bit_statistics(W)
        peak_bits = max(peak_bits, size)
        if largest > options.max_entry_bits:
            raise ResourceLimit("Exact entry bit budget exceeded")
        if options.max_seconds is not None and perf_counter() - started > options.max_seconds:
            raise ResourceLimit("Time budget exceeded between exact operations")

    def step(W, cost, parameter):
        nonlocal workspace
        observe(W)
        observe([parameter])
        if workspace is None or workspace.X is not W:
            workspace = _NewtonWorkspace(geometry, W, "auto")
        result = newton_step(geometry, W, cost, parameter, _workspace=workspace)
        observe(result.direction)
        observe(result.inverse)
        observe(result.multipliers)
        return result

    def finish(W, multipliers):
        observe(W)
        observe(multipliers)
        W, multipliers = symbolic(W), symbolic(multipliers)
        y = geometry.original_multipliers(multipliers)
        cert = verify_certificate(problem, W, y, tolerance)
        if not cert.valid:
            raise SolverError("Independent final certificate verification failed")
        slack = problem.C - sum((v * a for v, a in zip(y, problem.A)), sp.zeros(problem.n))
        return SolverResult(sp.ImmutableMatrix(W), y, sp.ImmutableMatrix(slack), cert,
                            sum(counts.values()), counts["centering"], counts["optimization"],
                            peak_bits, stored_bits, perf_counter() - started, tuple(history))

    # A constant objective, including d=0, is solved exactly without eta=1/0.
    if geometry.project(problem.C) == sp.zeros(problem.n):
        return finish(X, geometry.normal_coefficients(problem.C))

    delta = sp.Rational(1, 8 * ceil_sqrt_integer(problem.n))

    def iteration(W, cost, parameter, phase, first=None):
        nonlocal stored_bits
        if sum(counts.values()) >= options.max_iterations:
            raise IterationLimit(f"Iteration budget reached during {phase}; no optimality claim")
        first = step(W, cost, parameter) if first is None else first
        if first.decrement_squared > sp.Rational(1, 16):
            raise SolverError("Newton decrement exceeded 1/4 before short step")
        plus = W + first.direction
        if not is_psd(plus, strict=True):
            raise SolverError("First Newton step lost positive definiteness")
        second = step(plus, cost, parameter)
        # Same cost and parameter for both steps: decrements <=1/9, then <=1/64.
        centered = plus + second.direction  # Algorithm 2 extra centering step.
        observe(centered)
        if not is_psd(centered, strict=True):
            raise SolverError("Second Newton step lost positive definiteness")
        before = bit_size(centered)
        if options.rounding:
            rounded, error2 = round_iterate(geometry, centered)
        else:
            rounded, error2 = centered, sp.S.Zero
        check = step(rounded, cost, parameter)
        # Note Section 7.1: lambda <= (1/64)/(1-a) + a/(1-a)^2
        # with a<1/32 gives lambda <=95/1922 <1/16. Enforce this stronger
        # consequence: 1/9 alone is not enough for phase-I termination (8.2).
        if check.decrement_squared > sp.Rational(1, 256):
            raise SolverError("Post-rounding Newton decrement exceeded 1/16")
        if not geometry.equalities_hold(rounded):
            raise SolverError("An equality constraint was lost")
        after = bit_size(rounded)
        stored_bits = max(stored_bits, after)
        counts[phase] += 1
        info = IterationInfo(sum(counts.values()), phase, parameter,
                             check.decrement_squared, error2, before, after)
        if options.keep_history:
            history.append(info)
        if callback is not None:
            callback(info, sp.ImmutableMatrix(symbolic(rounded)))
        return rounded

    # Paper Section 4 / note Section 3.1: auxiliary cost is -g(X0) =
    # +pi_L(X0^-1). X0 is central at nu=1; Algorithm 3 prints the wrong sign.
    auxiliary_cost = as_qq(geometry.project(symbolic(X.inv())))
    nu = sp.S.One
    while True:
        barrier = step(X, zero_cost, sp.S.Zero)
        # Directly certify closeness to the analytic center. This permits an
        # early transition compared with the r/R bound in (9). By note 8.2,
        # boundedness plus post-rounding lambda<=1/16 and decreasing nu imply
        # this 1/12 test eventually succeeds (absent resource limits).
        if barrier.decrement_squared <= sp.Rational(1, 144):
            break
        X = iteration(X, auxiliary_cost, nu, "centering")
        nu = update_parameter(nu, delta, increase=False, compact=options.compact_parameters)

    # Defining reciprocal in (10), not its false range lower bound (note 4).
    # The difference of two Newton directions isolates -H^-1*pi_L(C).
    # sqrt_upper gives a <= U_C <2a, hence eta*a<=1/12; together with the
    # barrier decrement <=1/12 this starts phase II at decrement <=1/6 (8.1).
    with_cost = step(X, cost, sp.S.One)
    cost_direction = with_cost.direction - barrier.direction
    product = barrier.inverse * cost_direction
    product_q = as_qq(product)
    cost_norm2 = sp.QQ.to_sympy(trace_product(product_q, product_q))
    if cost_norm2 <= 0:
        raise SolverError("Nonconstant objective has a nonpositive Hessian norm")
    eta = 1 / (12 * sqrt_upper(cost_norm2))
    while True:
        current = step(X, cost, eta)
        if current.decrement_squared > sp.Rational(1, 16):
            raise SolverError("Optimization centrality invariant failed")
        # Note 6.2: z=current.multipliers, y=z/eta, and
        # eta*S = X^-1-X^-1*N*X^-1. Use this CURRENT X and eta, not the
        # multipliers before rounding or before the last parameter update.
        # Decrement<=1/4 gives 0<=gap<=5*n/(4*eta); increasing eta therefore
        # eventually meets any positive absolute target (8.3). Check the actual
        # gap, then independently verify both cones and ORIGINAL data at exit.
        dual = current.multipliers.scalarmul(sp.QQ.one / sp.QQ.from_sympy(eta))
        gap = sp.QQ.to_sympy(frobenius(cost, X) - frobenius(geometry._rhs, dual))
        if 0 <= gap <= tolerance:
            return finish(X, dual)
        X = iteration(X, cost, eta, "optimization", first=current)
        eta = update_parameter(eta, delta, increase=True, compact=options.compact_parameters)
