# Profiling the exact SDP solver

The latest measurements are in the
[November 29 native arithmetic study](diagnostics/optimization_2026-11-29_native/README.md).
It separates code changes from the effect of FLINT, retains all exact checks,
and adds a five-variable quartic SOS case. The November 24 and 26 findings below
describe the source versions archived with those studies.

The new study certified all 76 passes. Same-backend code changes reduced median
process CPU time by 1.06–1.91×; new code plus FLINT improved it by 1.56–2.61×
relative to the pre-change GMP solver. The five-variable SOS wall median fell
from 126.07 to 69.39 seconds. Wall times were variable, and some small cases
regressed in wall time despite lower CPU time; see the
[wall/CPU overview](diagnostics/optimization_2026-11-29_native/overview.png).
On the five-variable FLINT profile, Hessian assembly is now about 30%, bit scans
13%, and continued fractions 9%. The dense case instead spends about 70% in
rounding. See the [bottleneck figure](diagnostics/optimization_2026-11-29_native/bottlenecks.png)
and the study's explicit limitations before drawing performance conclusions.

The initial measurements below were collected on November 24, 2026. The production solver and arithmetic
implementation were **not changed** for that investigation. The diagnostic
driver is [`profile_solver.py`](profile_solver.py); instructions are also in the
[README](../README.md#profiling-and-auditing-rounding).
The mathematical regression run completed on November 25.

**Result:** all 20 main passes (five cases, two baselines plus a profile and an
audit each) completed with exactly verified certificates. Within each case, all
four final solutions were identical. No mathematical invariant or certificate
failure was detected. Continued fractions accounted for only **0.6-6.9%** of
profiled solve time on these cases; the full rounding stage could nevertheless
be expensive because of its surrounding exact matrix arithmetic.

## Method

The driver makes separate passes over the same problem and options:

1. **Baseline:** unprofiled solve with a lightweight iteration counter. Two
   repetitions describe normal solve time, not a statistical performance study.
2. **Profile:** Python's built-in `cProfile`, enabled only around `solve`.
3. **Audit:** additional exact recomputation of Newton equations and rounding
   invariants at every completed iteration. This can be much more expensive than
   the optimizer and is excluded from the baseline/profile passes.

Every successful pass writes a certificate, reloads it, checks original-data
primal and dual feasibility and the absolute gap, and brackets the independently
known optimum. SOS cases also require exact polynomial coefficient identity.
Successful outputs are compared by hashes of their exact X and y, not rounded
decimal values. SymPy's expression cache is cleared before each pass. Imports,
input construction, plotting, and the additional final certificate recheck are
outside the reported solve time; Geometry construction and the solver's own
final certificate verification are inside it.

Environment: Windows 11, Python 3.13.12, SymPy 1.14.0, GMP-backed rational arithmetic
(`GROUND_TYPES=gmpy`). Main experiments use absolute gap `1e-6`, compact path
parameters, a 20,000-bit **individual numerator/denominator** guard, 20,000 maximum
iterations, and a cooperative 300-second limit per pass. This is not a hard
operating-system memory/time quota. All supplied starting matrices are strictly
feasible; initialization is not being benchmarked.

`cProfile` is part of Python, not a package that needs installation from PyPI.
Its cumulative times include callees and can overlap. For example, continued
fractions are inside `round_iterate`, and `inverse` is called from multiple
stages. Use baseline runs for ordinary runtime and profiles for locating costs.
See [the Python 3.13 profiler documentation](https://docs.python.org/3.13/library/profile.html).
The CSV's `*_seconds_in_audit` fields are diagnostic only: in particular, its
rounding timer includes the nested coordinate observers/checks. The separate
cProfile pass has none of those additional audit observers.

## Measured runtime and bottlenecks

Raw records, profiles, certificates, exact matrix snapshots, and PNG/SVG plots
are under [`diagnostics/profiling_2026-11-24/`](diagnostics/profiling_2026-11-24/).

| Case | Matrix dimension / affine dimension | Iterations | Baseline median (s) | Newton (% of profiled solve) | All rounding (%) | Continued fractions (%) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `sqrt2` | 2 / 1 | 320 | 7.77 | 62.9 | 17.5 | 2.7 |
| `offcenter_trace` | 2 / 2 | 398 | 8.10 | 55.1 | 21.7 | 3.1 |
| `dense_0` | 3 / 5 | 340 | 66.56 | 30.0 | 57.7 | 6.9 |
| `rotated_sos_6` | 3 / 1 | 327 | 24.67 | 54.1 | 27.9 | 1.6 |
| `quartic_n3_k0` (3 polynomial variables) | 6 / 6 | 560 | 130.55 | 74.8 | 8.3 | 0.6 |

The dense case is a rational congruence of a trace SDP, not an SOS instance. It
uses the constraint Newton system; `sqrt2` uses the nullspace system. The
off-center case exercises 103 phase-I and 295 phase-II iterations. Thus this
study checks more than one Newton formulation or an already centered start.

In `dense_0`, `round_iterate` accounts for 50.97 of 88.40 profiled seconds. Its
direct callees include:

| Work inside rounding | Cumulative seconds attributed to this direct call |
| --- | ---: |
| Matrix/scalar arithmetic through SymPy binary-operation wrappers | 16.52 |
| `inner(Xinv, Xinv)` to construct the inverse-norm bound | 12.69 |
| Continued fractions | 6.11 |
| Trace evaluation for the local error check | 5.69 |
| Affine coordinate extraction | 4.34 |
| Matrix inverse | 2.09 |
| Affine reconstruction | 1.67 |
| Positive-definiteness verification | 1.47 |

These are **direct-call attributions**, not a claim that all matrix multiplication
occurs in the first row. The full call tree also shows substantial rational
normalization/GCD and conversion costs. In the small `sqrt2` case, Newton work
dominates, with many SymPy matrix operations, conversions, and object creations.
The expensive stage therefore depends on geometry and fraction sizes, not just
matrix dimension.

The dense profile attributes 15.12 seconds of self time to GMP integer GCD
calls and 13.22 cumulative seconds to `RationalField.to_sympy` (these overlap).
Inspection of the installed SymPy source shows that conversion constructs a
SymPy Rational from the native rational's numerator and denominator; that
constructor normally computes a GCD again. This is a concrete reason to test
fewer conversions or retaining native QQ-domain objects. It does not mean all
GCD work is redundant, and no installed-library patch was made.

The larger SOS case spends 169.86 of 226.95 profiled seconds in Newton steps.
The Hessian-entry lambda at `solver.py:124` accounts for 52.73 cumulative seconds;
`Geometry.normal_coefficients` accounts for 43.60. There are about **5.6 million
matrix-entry accesses**. Inverting matrices accounts for only about 1% of total
profiled time here. This specifically points toward reducing matrix indexing,
trace-expression evaluation, and repeated scanning of fixed constraint/basis
matrices before focusing on replacing the linear-system inversion routine.

## Does rounding actually happen?

Yes. The audit counts unequal matrix entries and unequal affine coordinates;
it does not infer a change merely because `round_iterate` was called.

| Case | Matrices changed / iterations | Bit size decreased | Bit size increased | Peak before-rounding matrix bits | Peak stored matrix bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| `sqrt2` | 320 / 320 | 320 | 0 | 1,745 | 125 |
| `offcenter_trace` | 397 / 398 | 397 | 0 | 1,975 | 127 |
| `dense_0` | 340 / 340 | 339 | 1 | 68,116 | 2,700 |
| `rotated_sos_6` | 327 / 327 | 327 | 0 | 8,644 | 568 |
| `quartic_n3_k0` | 559 / 560 | 559 | 0 | 9,306 | 648 |

The matrix bit proxy sums the encoding sizes of all entries, counting both
triangles. It is not peak RAM. Peaks in the two columns need not occur on the
same iteration. The median paired before/after size ratios are 13.20, 14.54,
and 24.93 respectively for these three cases.

**Compression is not monotone on every call.** The first `dense_0` rounding
increases the whole-matrix proxy from 600 to 1,324 bits. Affine reconstruction
can combine different rational denominators. The subsequent 339 rounds reduce
the proxy. The unchanged first `offcenter_trace` iterate is consistent with its
exactly centered auxiliary problem.

Across the five audit passes, 1,943 of 1,945 rounds changed the matrix; 1,942
reduced its bit proxy, one increased it, and two left it unchanged. The audit
checked 6,503 scalar Diophantine approximations and 7,955 Newton equations,
including the extra audit-only Newton calculations at the unrounded points.

For a concrete matrix change, the first `sqrt2` round is

```text
before = [[1, -82945/998784], [-82945/998784, 2]]
after  = [[1, -1/12],        [-1/12,        2]]
```

Its whole-matrix proxy decreases from 87 to 23 bits. Both diagonal equalities
remain exact, the rounded matrix remains positive definite, and the local
perturbation norm is approximately `0.00028884`, below `1/32`.

## What happens to accuracy?

The audit distinguishes three different quantities:

- **Rounding perturbation:** distance between the centered and rounded matrices
  in the local norm of the *unrounded* point, with exact squared value
  `trace((X_before^-1 * (X_after-X_before))^2) < 1/1024`.
- **Centrality:** the Newton decrement at the current cost and path parameter.
  The audit checks squared decrement at most `1/4096` before rounding and at most
  `1/256` afterward. This is not distance to the optimal matrix.
- **Optimization error:** primal objective minus the independently known optimum,
  plus an exactly verified primal-dual gap at the stored optimization iterates.
  Approximate values in figures are display-only; decisions use exact arithmetic.

Rounding can increase or decrease the objective error. In `sqrt2`, 160 of 320
rounds increase the primal objective relative to the just-centered matrix. The
second round increases it by approximately `0.00010751035`. This is permissible:
rounding controls representation size and introduces a bounded perturbation;
the Newton steps and parameter updates drive optimization. The final exact
certificate still meets the absolute objective-gap target.

Phase I follows an auxiliary centering objective. Its original objective value
need not decrease: the initial rise in the six-by-six SOS plot occurs during
centering, before optimization of the original objective.

The largest observed local perturbations in the first three cases are about
`0.0055244`, `0.0016266`, and `2.5407e-7`, all below `0.03125`. The dense case's
perturbations are much smaller than the allowed budget. That suggests studying
how conservative the coordinate bounds are, but does not establish that a
different rounding policy will be faster or have the same complexity proof.

## Control with iterate rounding disabled

The two audit-only controls in
[`diagnostics/profiling_unrounded_2026-11-24/`](diagnostics/profiling_unrounded_2026-11-24/) use the same
inputs, `1e-6` target, 20,000-bit entry guard, and compact path parameters:

| Case | Rounded audit | Unrounded audit |
| --- | --- | --- |
| `sqrt2` | Certified after 320 iterations | Entry-bit guard after 2 completed iterations |
| `rotated_sos_6` | Certified after 327 iterations | Entry-bit guard after 1 completed iteration |

Neither unrounded run returns a certificate or makes an optimality claim. The
guard also observes intermediate Newton objects, so the last *completed*
iteration's matrix need not itself exceed 20,000 bits. Raising the guard could
allow more progress. These are arithmetic-growth controls, not a speed comparison
between a completed solve and an early failure, and not a comparison with
SDPA-GMP. No continued-fraction calls occurred in either unrounded audit.

Reproduce these controls with:

```bash
python benchmarks/profile_solver.py --cases sqrt2 rotated_sos_6 --digits 6 --stages audit --no-rounding --max-seconds 300 --no-plots --output benchmarks/scratch/my_unrounded_audit
```

## Correctness checks and their limits

For every observed Newton call, the audit checks:

```text
X * Xinv = I
A(N) = 0
Xinv*N*Xinv + parameter*C - Xinv - A*(multipliers) = 0
reported decrement^2 = trace((Xinv*N)^2) >= 0
```

It also checks every continued-fraction result against both its strict error
bound and denominator bound, recomputes rounding errors, checks original
equalities and PD before/after rounding, checks centrality, and verifies
intermediate phase-II primal-dual pairs against the known optimum. The new
tests deliberately corrupt Newton directions, multipliers, inverses, decrements,
rounding errors, equalities, definiteness, and final certificates to ensure the
diagnostic rejects them. Short-prefix regression tests confirm that observers
preserve the original trajectory and restore patched functions after exceptions.

These checks support correctness on the tested trajectories. They are not a
proof for every SDP, do not provide a complete Turing complexity theorem for
the modified implementation, and do not remove the boundedness/strict-start
assumptions. Both solver and checker share SymPy and some exact primitives;
analytical optima and existing independent algebraic tests provide additional
checks rather than a wholly separate arithmetic implementation.

### Regression validation

**146 selected tests passed**, including all 20 new profiling tests and the
existing 50- and 100-digit irrational-optimum cases. The selected files cover
exact arithmetic, affine geometry, the corrections-note invariants, optimizer
behavior, profiling diagnostics, and certificate serialization. This was not a
rerun of the external-solver adapter or entire repository test suite.

```bash
python -m pytest tests/test_exact.py tests/test_geometry.py tests/test_paper_corrections.py tests/test_solver.py tests/test_profiling.py tests/test_serialization.py -q --durations=10
```

The unmodified [test transcript](diagnostics/profiling_2026-11-24/tests.txt) reports 15,039.41
seconds of elapsed time, dominated by the 50- and 100-digit tests. There were long
gaps in this interactive session and no continuous CPU-time log for those tests;
the cause of the elapsed-time inflation was not established. These timings are
retained for transparency and are **not used as controlled performance evidence**.
All baseline/profile measurements in the tables above were completed before the
regression suite. For a shorter correctness run, append `-m "not slow"` to omit
the two high-accuracy tests.

Profiling here used a `1e-6` target. Passing higher-accuracy correctness tests
does not establish that the same timing percentages hold at higher accuracy.
To investigate that separately, run, for example:

```bash
python benchmarks/profile_solver.py --cases sqrt2 --digits 30 --stages baseline profile --max-seconds 600 --no-plots --output benchmarks/scratch/my_profile_30digits
```

## What to optimize next

1. **Reduce exact matrix-work and conversion costs.** Investigate avoiding full
   products when only a trace is needed, retaining QQ-domain representations,
   and reusing work when the same iterate is checked and then used at the next
   path parameter. Cache the nonzero entries of fixed constraints/basis matrices
   or flatten a varying matrix once instead of repeatedly indexing it for every
   inner product. Each change needs matched certificates and unprofiled timings.
2. **Optimize the rounding stage's supporting calculations.** In the dense case,
   the inverse Frobenius-norm computation and local-error arithmetic cost much
   more than the continued-fraction loop. Evaluate cheaper *certified* norm
   bounds and equivalent exact trace calculations while retaining safety checks.
3. **Study rounding tightness and geometry.** Large gaps between achieved and
   allowed perturbation may leave room for a different denominator policy.
   Measure the resulting intermediate bits, iteration counts and runtime; a
   looser approximation must still satisfy the centrality/feasibility conditions.
4. **Treat an arbitrary-precision Newton implementation as a separate experiment.**
   These profiles do not justify a rewrite solely because continued fractions
   might be slow. An inexact-Newton/exact-verification variant would need a clear
   error-control argument and comparison with the existing exact trajectory.

These were the priorities at the end of the November 24 profiling task. The
November 26 implementation work below applies the equivalent-arithmetic parts
of items 1 and 2; the original measurements remain an unchanged baseline.

## Reproduce and inspect

Activate the existing environment in the project directory (Git Bash):

```bash
source .venv/Scripts/activate
python benchmarks/profile_solver.py --cases sqrt2 --digits 6 --output benchmarks/scratch/my_profile
python -m pstats benchmarks/scratch/my_profile/sqrt2-rounded/solver.prof
```

In `pstats`, use `sort cumulative`, `stats 25`, `callees round_iterate`, and `quit`.
For the full main experiment:

```bash
python benchmarks/profile_solver.py --cases sqrt2 offcenter_trace dense_0 rotated_sos_6 quartic_n3_k0 --digits 6 --repeats 2 --max-seconds 300 --output benchmarks/scratch/my_profile_suite
```

Open the case's `rounding.png`, `iterations.csv`, and `matrices.json` to inspect
its actual changes. The first, second, tenth, and final completed matrix pairs
are saved exactly. Use a new output directory for each experiment; existing case
summaries are not overwritten. See the README for all fields and the unrounded
control command.

## November 26: optimizing equivalent exact arithmetic

The optimizer now uses the same equations with less matrix construction and
conversion work. The changes are in [`_linalg.py`](../src/sdp_ipm/_linalg.py),
[`exact.py`](../src/sdp_ipm/exact.py), [`problem.py`](../src/sdp_ipm/problem.py),
and [`solver.py`](../src/sdp_ipm/solver.py).

- **Direct traces:** compute `tr(AB) = sum A_ij B_ji` instead of forming every
  entry of `AB`. For dense square factors, this reduces the scalar products for
  each trace from cubic to quadratic in matrix dimension. Intermediate factors
  such as `X^-1 B_i` need not be symmetric; the transposed indices are essential.
- **Symmetric Newton systems:** construct only one triangle of the Hessian or
  Schur matrix, then mirror it. This uses `tr(P_i P_j) = tr(P_j P_i)` exactly.
- **Native rational intermediates:** retain Newton and rounding calculations in
  SymPy's QQ domain and convert at the interface. This removes many symbolic
  scalar operations and repeated conversions; it introduces no floating point.
- **Fixed matrix maps:** cache constraints and tangent-basis matrices as sparse
  linear maps, so all inner products with a changing matrix are evaluated
  together. These caches belong to one solve's Geometry. They do not retain a
  history of changing iterates. They add fixed-data storage; no reduction in
  peak RAM or new space-complexity bound is claimed.
- **Exact checks and accounting:** evaluate the same Schur-complement PSD test
  on native rational rows, and calculate matrix/entry bit sizes in one native
  entry scan. Zero pivots, strict definiteness, zero-entry storage, both matrix
  triangles, and the existing bit guard retain their original meanings.

The implementation uses SymPy's public
[DomainMatrix API](https://docs.sympy.org/latest/modules/polys/domainmatrix.html),
without patching installed libraries. GMP remains optional. The continued-fraction
algorithm, inverse-norm rounding bound, parameter schedule, exact invariant
checks, certificate conditions, and supported class of SDPs are unchanged.
Testing the Python backend exposed SymPy's speculative QQ-to-ZZ conversion
trying to print integers longer than Python's decimal-string limit. `inner`
uses field-domain selection to avoid that probe while retaining its symbolic
fallback; no global integer-string limit was disabled.

`profile_solver.py` now also records process CPU seconds, separately from wall
seconds. The comparison script rejects failed/uncertified runs, mismatched
settings or environments, and changed exact solutions/iteration/bit statistics.
Its medians include only unprofiled baseline passes, not audit or cProfile time.

### Final measurements and exact agreement

Three unprofiled runs per version/case used the same machine, Python 3.13.12,
SymPy 1.14.0 with GMP, cold SymPy expression caches, absolute gap `1e-6`, and
600-second cooperative limits. The reference solver was imported from an
isolated copy of the original source; the working source was not switched or
overwritten. No test suite ran concurrently with these final timed passes.
Times cover `solve`, including Geometry and the production final certificate
check, but exclude imports, instance construction, plotting, and extra audits.

| Case | Matrix dimension | Before wall median (s) | After wall median (s) | Wall speedup | CPU speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| `sqrt2` | 2 | 7.26 | 2.66 | 2.73x | 2.70x |
| `offcenter_trace` | 2 | 6.83 | 2.95 | 2.32x | 2.34x |
| `dense_0` | 3 | 69.52 | 25.41 | 2.74x | 2.36x |
| `rotated_sos_6` | 3 | 24.70 | 6.74 | 3.67x | 3.32x |
| `quartic_n3_k0` (3 polynomial variables) | 6 | 120.75 | 12.42 | 9.73x | 9.48x |

See the [chart](diagnostics/optimization_2026-11-26/comparison.png),
[SVG](diagnostics/optimization_2026-11-26/comparison.svg), and
[individual wall/CPU timings](diagnostics/optimization_2026-11-26/comparison.json).
The chart's whiskers show observed min/max, not confidence intervals. There was
wall-time variability: the reference dense case took 62.87-90.55 wall seconds,
versus 56.70-60.08 process CPU seconds. All three samples are retained. These are
small repeated measurements on one machine, not a statistical study across
hardware, matrix sizes, or precisions.

**All 40 final passes certified:** 15 reference baselines, plus 15 optimized
baselines, five profiles, and five full iteration audits. Every case retained
identical exact X/y hashes, final gaps, phase/iteration counts, peak observed
matrix bits, and maximum stored iterate bits. The optimized audits checked
1,945 rounds. Comparing with the November 24 audit gave identical values for
all 1,945 non-timing records and all 20 saved before/after matrix checkpoints.
Only selected full matrices are stored; the record comparison is not a stored
full-matrix comparison at every iteration.

The **unoptimized** certificate checker also independently reloaded and accepted
all 25 optimized certificates, including its original inner-product and PSD
implementations. [`validation.json`](diagnostics/optimization_2026-11-26/validation.json)
records these counts, checker source hashes, and a check that the measured
source hashes match the working solver. Reproduce this additional check with
[`validate_optimization.py`](validate_optimization.py), after extracting
the reference archive as shown below.

### Remaining costs and interpretation

The final six-by-six profile has about 71,846 matrix-entry accesses, compared
with about 5.6 million in the original November profile of the same trajectory.
The remaining Newton work takes 8.60 of 28.23 profiled seconds. Original-equality
checks still take 6.28 seconds, PSD tests 4.10, and bit statistics 2.22. These
cumulative attributions can overlap; they must not be added as disjoint stages.
Batching the checks of original constraints and reducing the remaining matrix
validation/conversion work are reasonable next targets.

In the dense case, full rounding remains the largest stage: 18.67 of 32.34
profiled seconds. Continued fractions account for 5.84 seconds (about 18% of
the solve), a larger fraction now that other work is cheaper. Exact rational
matrix products and fraction comparisons are further candidates. This does
not call for dropping rounding or its exact safeguards.

These are implementation speedups of the same exact method, with unchanged
observed arithmetic trajectories and bit statistics. They do not establish a
new convergence/space theorem, generic support for all SDPs, or a runtime
advantage over SDPA-GMP or Macaulay2. The subsequent [November 29 comparisons](REPORT.md#november-29-external-comparisons-after-optimization)
measure the optimized solver against those external workflows. Performance at higher precision and larger matrix
dimensions has not been measured in this optimization experiment.

The final regression suite passed **248 tests**, with **one POSIX-only test
skipped on Windows**, including the 50- and 100-digit irrational-optimum cases.
Another **132 targeted tests passed with `SYMPY_GROUND_TYPES=python`**. The latter
exercise the native kernels, exact arithmetic, geometry, and diagnostic checks
without GMP. New tests cover nonsymmetric factors, empty systems, redundant
constraints, both Newton formulations, tiny/singular PSD pivots, sparse matrices,
20,000-bit entries, symbolic inner products, and unchanged rounding formulas.
The full test suite is correctness evidence, not a new performance benchmark.

The final test logs and raw runs are under
[`diagnostics/optimization_2026-11-26/`](diagnostics/optimization_2026-11-26/). Its
[`manifest.json`](diagnostics/optimization_2026-11-26/manifest.json) distinguishes final
measurements (`before_final` / `after_final`) from development runs that were later removed as superseded.
The interrupted intermediate regression log and first failed Python-backend
log were removed during organization and are not counted as final validation. The latter led to the conversion fix
described above; the complete final logs are `tests-final.txt` and
`tests-python-rationals-final.txt`.

### Reproducing the optimization comparison

From the project directory, in Git Bash on Windows:

```bash
source .venv/Scripts/activate
python -m pytest -q
python -m zipfile -e benchmarks/diagnostics/optimization_2026-11-26/before_source.zip tmp/optimization_reference
PYTHONPATH="$PWD/tmp/optimization_reference/src" python tmp/optimization_reference/benchmarks/profile_solver.py --cases sqrt2 offcenter_trace dense_0 rotated_sos_6 quartic_n3_k0 --digits 6 --stages baseline --repeats 3 --max-seconds 600 --no-plots --output benchmarks/scratch/my_before
python benchmarks/profile_solver.py --cases sqrt2 offcenter_trace dense_0 rotated_sos_6 quartic_n3_k0 --digits 6 --stages baseline profile audit --repeats 3 --max-seconds 600 --no-plots --output benchmarks/scratch/my_after
python benchmarks/compare_profiles.py --before benchmarks/scratch/my_before --after benchmarks/scratch/my_after --output benchmarks/scratch/my_comparison
python benchmarks/validate_optimization.py --reference-source tmp/optimization_reference --after benchmarks/scratch/my_after --output benchmarks/scratch/my_comparison/validation.json
```

The archive contains the solver from revision
`c76ac4970f9c06778d6f6f4c7f1aabdec65f2466` plus the profiling driver updated to
record CPU time. The temporary `PYTHONPATH` selects that extracted solver only
for the reference command. It does not replace the working implementation or
reinstall dependencies. Use fresh output directories and run timed commands
sequentially, without a concurrent test suite. The full audit is deliberately
expensive; `--stages baseline` is sufficient when only measuring normal runtime.
