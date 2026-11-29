# Validation and comparison results

Browse the [comparison index](README.md) for dated runs with figures. Exact-only
studies are under [diagnostics](diagnostics/README.md). Historical measurements
and manifests are unchanged; [ORGANIZATION.json](ORGANIZATION.json) records file
relocations and removal of superseded pilots. Embedded old command paths are
provenance, not current file locations.

## November 29: external comparisons with FLINT

The current optimized solver was rerun with **FLINT exact rational matrices**
against **SDPA-GMP + exact projection** and **Macaulay2 1.22/CSDP + rational
recovery**, all in the same Ubuntu WSL environment. The new
[comparison folder](comparisons/2026-11-29-native-flint/README.md) contains the
105 trials, three comparison figures, settings, raw evidence, and measured
source archive. The existing cases, targets, and budgets were preserved.

All **36 balanced trials** certified. Median end-to-end seconds:

| Variables | Exact + FLINT | SDPA-GMP | M2/CSDP |
| ---: | ---: | ---: | ---: |
| 2 | 2.81 | 1.39 | 3.97 |
| 3 | 4.80 | 1.25 | 2.66 |
| 4 | 14.03 | 1.41 | 2.81 |
| 5 | 45.94 | 1.87 | 3.17 |

The scaled k=6 sweep has **21/27 target successes**: exact IPM still reaches
its budget at n=3 and n=4 in every repetition, while GMP and M2 certify all
their trials. All **18 high-accuracy trials** certify an absolute primal-dual
gap of 1e-35; GMP remains faster. M2's rotated k=6 and k=12 controls still fail
rational certification under all six tested settings. Both exact IPM and GMP
certify the paired `rotated_sos_6` case. This is a reliability example against
that M2/CSDP recovery pipeline, not an advantage over GMP or every M2 method.

The new run does **not** demonstrate a speed advantage over SDPA-GMP. It also
does not isolate optimization-only speedup versus the historical WSL run:
arithmetic backends and workstation conditions differ, and substantial timing
variation is retained. The largest exact median is higher than the historical
31.62 seconds. See the [new methods and commands](comparisons/2026-11-29-native-flint/METHODS.md)
and [full tables](comparisons/2026-11-29-native-flint/summary.md) for timing
boundaries, failures, and limits on interpretation.

## November 29: native arithmetic implementation study

The [November 29 native arithmetic optimization study](diagnostics/optimization_2026-11-29_native/README.md)
contains a new source revision, same-backend before/after measurements, a
separate FLINT experiment, and post-change profiles. It is a Windows
implementation study. The older WSL external comparisons below predate that revision;
their timings must not be combined with the new Windows timings to infer a
speed advantage over another solver.

That study verified all 76 passes, with matching exact solutions across
variants. The five-variable SOS wall median improved from 126.07 to 96.00
seconds with code changes alone, and to 69.39 seconds with FLINT. Across six
cases, combined median CPU improvements were 1.56–2.61×; wall-clock outcomes
were mixed. The study retains the regressions, shared-workstation limitations,
independent certificate rechecks, and new bottleneck profiles in its own folder.

## November 29: external comparisons after optimization

The optimized exact solver was rerun against the installed **SDPA-GMP** and
**Macaulay2 1.22 / CSDP 6.2.0** workflows in Ubuntu WSL. The production solver
was not changed during this experiment. The main comparisons use three fresh
processes per case/backend, sequential execution, and the same exact audits and
backend settings as the earlier experiments. Successful numerical workflows
include rational recovery; this is not a comparison against unverified floating
output alone.

### Balanced quartics: every tested size now finishes

All **36/36 trials** certified the exact polynomial identity, PSD, and absolute
trace error at most `1e-6`. The exact solver completed all sizes through five
variables within the 60-second wall cap, including the four- and five-variable
cases that exhausted this budget in the historical sweep.

| Polynomial variables | Gram dimension | Exact IPM | GMP + projection | M2/CSDP + recovery |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 3 | 1.80 s | 0.77 s | 2.15 s |
| 3 | 6 | 3.79 s | 0.92 s | 1.65 s |
| 4 | 10 | 11.35 s | 1.44 s | 2.73 s |
| 5 | 15 | 31.62 s | 1.23 s | 2.28 s |

Each entry is the median **end-to-end** time of three successful trials,
including imports, construction, backend startup, solve, reconstruction, audit,
and export. Startup overhead makes the small cases appear closer than their
solver costs: at four variables the respective median solve/reconstruction
times are approximately **10.47 s, 0.092 s, and 1.56 s**. GMP remains faster in
the inner work. These results establish improved practical reach for this exact
implementation on the tested family, not a speed advantage over GMP.

See the [balanced chart](comparisons/2026-11-29-post-optimization/balanced-k0.png),
[SVG](comparisons/2026-11-29-post-optimization/balanced-k0.svg), and
[raw report](comparisons/2026-11-29-post-optimization/balanced.json).

### Coefficient scaling remains a performance limit

With coefficient-weight exponent `k=6` (polynomial coefficients up to `1e12`),
the target remains `1e-6` in original objective units and the wall cap remains
60 seconds. This changes both conditioning and the accuracy required relative
to the objective scale; it should not be interpreted as a pure dimension test.

| Variables | Exact IPM | GMP + projection | M2/CSDP + recovery |
| ---: | --- | --- | --- |
| 2 | 3/3 certified; 3.18 s | 3/3 certified; 0.88 s | 3/3 certified; 2.47 s |
| 3 | 0/3; three cooperative time limits | 3/3 certified; 1.07 s | 3/3 certified; 1.81 s |
| 4 | 0/3; three cooperative time limits | 3/3 certified; 0.87 s | 3/3 certified; 2.00 s |

Times are successful end-to-end medians; failed-attempt times are retained in
the raw report and are not solve times. The exact worker reserves ten seconds
for startup/cleanup, as in the original harness. The failures are time-budget
outcomes, not returned invalid mathematical certificates. Both numerical
workflows pass all nine scaled trials. GMP uses 256 bits throughout the
balanced sweep and 288 throughout this scaled sweep; neither shows an increase
in configured precision as the number of variables rises.

See the [scaled chart](comparisons/2026-11-29-post-optimization/scaled-k6.png),
[SVG](comparisons/2026-11-29-post-optimization/scaled-k6.svg), and
[raw report](comparisons/2026-11-29-post-optimization/scaled.json).

### High accuracy: GMP still wins on these cases

All **18/18 trials** produced valid exact primal-dual certificates at an
absolute gap of `1e-35`: nine from the exact IPM and nine from GMP followed by
rational projection. The GMP stopping settings were tightened to 65 digits,
with `lambdaStar=1e25`, as in the earlier tuned comparison. Projection uses the
original equality constraints, not the analytical optimum.

| Case | Exact IPM median (s) | GMP execution + projection/check median (s) | Certified trials per workflow |
| --- | ---: | ---: | ---: |
| `sqrt2` | 4.957 | 0.0345 | 3/3 |
| `sos_12` | 8.819 | 0.0606 | 3/3 |
| `rotated_sos_6` | 14.787 | 0.0611 | 3/3 |

These are **inner timings**, not the end-to-end timings above. Exact time
includes the solver's certificate check; GMP time combines native execution
and rational projection/certification, excluding input export/output parsing.
Imports and the extra common audit are excluded. All individual timings and
observed ranges are retained; for example, GMP's `sos_12` times range from
0.041 to 0.206 seconds. Three trials on one machine are descriptive evidence,
not confidence intervals. The rerun establishes no speed or certification
advantage over this tuned GMP workflow on these cases.

See the [high-accuracy chart](comparisons/2026-11-29-post-optimization/high_accuracy.png),
[SVG](comparisons/2026-11-29-post-optimization/high_accuracy.svg), and
[raw report](comparisons/2026-11-29-post-optimization/high_accuracy.json).

### The specific Macaulay2 robustness contrast persists

The **24 control runs** repeat eight settings at coefficient scales `k=0,6,12`.
All eight `k=0` controls return exact SOS certificates. At each of `k=6,12`,
the original-basis trace control succeeds, whereas all six rotated settings
and the original-basis feasibility-only setting return no exact SOS certificate.
The totals are ten exact SOS successes, four numerical dual-infeasible statuses,
and ten numerical-feasibility reports followed by failed exact recovery.
Numerical status alone is not accepted as an exact mathematical conclusion.

In particular, the exact IPM and GMP both certify `rotated_sos_6` to `1e-35`,
while this Macaulay2/CSDP workflow fails to return an exact SOS certificate for
that representation. Scalar normalization and the tested `RoundTol` changes
do not rescue it. The successful original-basis controls show why this is a
representation/settings-dependent robustness contrast, not evidence that
Macaulay2 generally cannot solve the polynomial. The exact solver also receives
a supplied strict start that is already an SOS witness, so this is an
optimization/certification experiment rather than SOS discovery from scratch.
No current exact-IPM success is claimed for `rotated_sos_12`, which was not in
the high-accuracy rerun. The complete control table and transcripts are in
[the raw report](comparisons/2026-11-29-post-optimization/m2_controls.json) and
[the generated summary](comparisons/2026-11-29-post-optimization/summary.md).

### Reproducibility and interpretation

All **105 final trials** are preserved: 36 balanced, 27 scaled, 18 high-accuracy,
and 24 Macaulay2 controls. Reloading verified all **57 successful Gram
certificates** and **18 primal-dual certificates**; all **24 Macaulay2 transcripts**
were reparsed and audited. Measured source hashes match the working solver.
The same saved artifacts also passed a second reload audit from the copied
Windows workspace; the counts above refer to distinct certificates, not the
number of repeated checks.
The benchmark/adapter suite passed **46 tests** in the native WSL environment
before timing, in addition to the earlier Windows and original-WSL passes.
See [validation counts](comparisons/2026-11-29-post-optimization/validation.json),
[the test log](comparisons/2026-11-29-post-optimization/benchmark-tests.txt),
[the command/source manifest](comparisons/2026-11-29-post-optimization/manifest.json), and
[the archived code](comparisons/2026-11-29-post-optimization/source.zip).

The final outputs and a copy of the existing Python packages use native WSL
`/var/tmp` storage, with durable workspace checkpoints between experiment groups.
No dependencies were installed or upgraded. Source and the GMP binary remain
in the original workspace. Backend executable hashes match the historical
sweep. A partial run affected by a OneDrive file-replace error and a subsequent
run whose `/tmp` data disappeared before reload verification are excluded.
Because package/output storage and run date differ from historical experiments,
historical end-to-end ratios are not controlled measurements of optimization
speedup. The November 26 before/after study below supplies that separate evidence.
The supplied-start advantage for the exact solver and the structured, known-SOS
nature of the instances also remain. See the
[full protocol and reproduction commands](comparisons/2026-11-29-post-optimization/METHODS.md).

## November 26: exact arithmetic optimizations

The solver now retains native QQ intermediates, computes traces without full
matrix products, builds one triangle of each Newton system, caches fixed matrix
maps, and reduces indexing in exact PSD/bit checks. Rounding, parameter updates,
and exact certificate conditions are unchanged.

Three unprofiled repetitions per version/case at absolute gap `1e-6` showed
**2.32-9.73x wall-time speedups** over the original implementation. The six-by-six
SOS case improved from **120.75 to 12.42 seconds** (medians); its CPU-time speedup
was **9.48x**. The dense three-by-three case improved from **69.52 to 25.41
seconds**, with a **2.36x CPU-time speedup**. Wall-time variability is retained
in the raw data and chart; these measurements use one machine and a small corpus.

All 40 final passes certified with identical exact solutions, gaps, iterations,
and observed bit statistics per case. The original checker accepted all 25
optimized certificates; 1,945 audit records and 20 full matrix checkpoints match
the earlier audit. The full suite passed **248 tests, with one platform skip**,
including 50/100 digits; **132 targeted tests also passed without GMP**.

See [the methods, complete table, limits, and reproduction commands](PROFILING.md#november-26-optimizing-equivalent-exact-arithmetic),
the [comparison chart](diagnostics/optimization_2026-11-26/comparison.png), and
[raw timings](diagnostics/optimization_2026-11-26/comparison.json).
This compares two versions of this solver; it makes no new performance claim
against SDPA-GMP or Macaulay2.

## November 24: solver profiling and rounding audit

See [PROFILING.md](PROFILING.md) for the new measurements, exact matrix snapshots,
per-iteration plots, and reproducible commands. The production optimizer is
unchanged. Five representative cases completed two normal runs, one cProfile
run, and one exact iteration audit each: **20/20 successful certificates** were
saved and rechecked, with identical final solutions across passes for each case.

The audits checked 1,945 short-step rounding events, 6,503 scalar Diophantine
approximations, and 7,955 Newton equations. Rounding changed 1,943 matrices and
reduced the whole-matrix bit proxy in 1,942 events. One early dense-case rounding
increased the proxy, so compression is not guaranteed on every individual call.

Continued fractions used only **0.6-6.9%** of profiled solve time across this
corpus. Newton construction dominated the six-by-six SOS case (74.8%), while
the entire rounding stage dominated a dense three-by-three case (57.7%), mainly
through its supporting exact arithmetic. The unrounded controls exceeded their
entry-bit guard after one or two completed iterations. These results favor
investigating matrix operations, conversions, and exact norm calculations before
replacing continued fractions. They establish no advantage over SDPA-GMP and no
general correctness or complexity theorem.

Validation completed November 25: **146 selected mathematical and diagnostic
tests passed**, including the existing 50- and 100-digit cases and 20 new
profiling tests. See the [validation scope and raw log](PROFILING.md#regression-validation).
The unusually long test wall-clock durations are retained separately from the
controlled solve/profile measurements and are not used for performance claims.

## Corrections-note audit

This source audit addresses the supplied 15-page
`de_klerk_vallentin_exact_arithmetic_corrections.pdf`, titled *Corrections and an
exact rational implementation of the de Klerk-Vallentin algorithm*. Its SHA-256 is
`d6cbd00c71593a739e9896abc19a8ea18c458b0f8daddf60076b5e430c9de2fe`.
The note reviewed an earlier README rather than this source tree. Its mathematical
claims were checked against the code and the referenced arXiv v2 formulas before
making the changes below. Neither the note nor this audit is an author-issued
erratum; no claim about corrections in the journal version is made.

| Note section | Source audit and action | Regression evidence |
| --- | --- | --- |
| 1, 5.2: affine and spectral bounds | `SDPProblem` previously imposed the sufficient but unnecessarily restrictive condition `X0-r*I>=0`. It now treats `r,R` as caller-supplied affine-ball assumptions and accepts a separate optional `rho`, validated by `rho>0` and `X0-rho*I>=0`. Neither affine containment is certified by the constructor. | The fixed-coordinate `diag(1/100,1+s,1-s)` family accepts `r=1,R=2,rho=1/100` and optimizes successfully. Invalid spectral bounds and a singular starting point are rejected. |
| 3: auxiliary cost, update directions and loop guard | Already implemented correctly: `+pi_L(X0^-1)`, decreasing `nu`, increasing `eta`, and separate barrier-decrement / exact-gap stopping tests. Comments now reference the derivation and distinguish these pseudocode errors from later false bounds. | Existing auxiliary-sign and noncentral-start trajectory tests, with stronger invariant checks. |
| 4: equation (10) and later bounds | Initialization already uses the defining reciprocal, with `a<=U_C<2a`; no printed range bound is used. Equation (14) prints `r*||C||_F/6`, not its reciprocal. | Exact counterexamples to (10)/(14), plus first-parameter checks under objective scales `1e-20`, `1`, and `1e20`. |
| 5.1-5.3: global norm estimate | Documentation now identifies both the missing determinant assumption and the counterexample to Lemma 5.1 itself. The valid trace estimate uses a distinct spectral `rho`. The solver continues using direct local norms, without adding an unnecessary global rounding path. | `det(S0)=3/100` example; an explicit central pair with `S11=100` while the claimed bound is below `702/25`; checks of the replacement trace identity and bounds on known rational central pairs. |
| 6: Newton system and dual recovery | Both exact Newton systems already use the correct sign and scaling. Final multipliers come from the current `X,eta`, are divided by `eta`, mapped back through redundant-row removal, and checked with the original objective. | An independent scalar Schur-system calculation checks the final multiplier with a nonzero normal cost component and redundant equalities. Existing geometry and certificate-tampering tests remain in place. |
| 7.1-7.2: local rounding | The approximation rule already targets error `<1/32`, measured at the unrounded point after two Newton steps. Its defensive check previously allowed `<=1/16`; it now requires squared error `<1/1024`. The post-rounding decrement check is strengthened from `<=1/9` to `<=1/16`. | Threshold-equality and overshoot rejection, including a perturbation that would wrongly pass if measured at the rounded point; exact Newton-contraction and post-rounding centrality checks. |
| 7.3: parameter compression | The existing rational grid has the required relative progress interval `[delta/2,delta]`. A runtime check now enforces both ends of that interval. | Existing tests cover both directions, several step sizes, and parameter scales from `1e-100` to `1e100`; the literal schedule remains supported. |
| 8-9: termination versus complexity | README and comments now explain why the stronger post-rounding bound supports phase-I termination and why `gap<=5*n/(4*eta)` supports phase II. This is not a complete polynomial bit-complexity argument. | End-to-end certified solves and high-accuracy tests; tests are evidence for the implementation, not a substitute for a uniform complexity proof. |

The stricter guards are consistent with the existing iterate-generation rule;
they do not introduce a new rounding formula or intentionally change its path.
The `r` constructor behavior is an API change: it no longer certifies a spectral
condition under that name. Callers who want the old spectral check should supply
`rho=r` explicitly. Bounds remain optional and are not needed by certificate
verification, so the portable certificate format is unchanged.

The focused audit passed **40 tests**. On October 16, the complete Windows suite
passed with **162 passed, 1 skipped in 631.91 seconds**, including 50- and
100-digit absolute-gap tests, the existing SOS cases, and all **21 new correction
regressions**. The skipped test requires POSIX process groups; it passed in the
earlier WSL validation. An existing portable demo certificate also reverified
successfully under the revised code. Reproduce in an activated venv:

```bash
python -m pytest -q tests/test_paper_corrections.py
python -m pytest -q
```

The earlier benchmark JSON files retain their original source hashes and timings.
They have not been silently replaced with measurements of this revised version.
The rounding-ablation column labels below were also corrected: `bit_size` sums a
matrix/vector encoding-size proxy; it does not report the largest entry's bits.
The `max_entry_bits` resource guard is a separate, per-numerator/denominator limit.

## Growing n-variable SOS comparisons

The new `nvar_sos.py` harness uses the structured quartic family
`f=(sum_i a_i*x_i^2)^2`, with `a_i=10^floor(k*i/(n-1))`. It varies the number of
polynomial variables independently of the coefficient-weight range. The basis
contains **all** degree-two monomials: n=2,3,4,5 produces Gram dimensions
N=3,6,10,15, coefficient-equality counts m=5,15,35,70, and affine dimensions
d=1,6,20,50. This is increasing problem size at fixed degree, not exponential
growth in n and not a search for Hilbert-Artin multipliers.

All backends minimize the same unscaled Gram trace. Its exact optimum is
`sum_i a_i^2`: the `x_i^4` coefficients fix those diagonal entries, the remaining
diagonals of a PSD matrix are nonnegative, and a rank-one Gram matrix attains
the lower bound. A PD diagonal starting matrix with strictly larger trace is
supplied to the exact backend. Hence these are known-SOS optimization controls,
not examples of discovering an unknown nonnegativity proof. The known optimum
is used only in the common independent audit, never in solving/reconstruction.

The numerical workflows are **SDPA-GMP followed by exact affine projection** and
**Macaulay2 1.22 `solveSOS`, with CSDP and its built-in rational recovery**. This
does not test `sosdecTernary`. Numerical solver status is insufficient: a target
success requires an exact polynomial identity, exact PSD, and absolute trace
error at most the specified tolerance. SOS feasibility without trace accuracy
has a separate status. Saved successful candidates can be rechecked from disk.

The main timing is fresh-process wall time including imports, construction,
backend startup, solving, reconstruction, verification, and candidate export.
Solve/reconstruction and audit timings are also retained, so startup overhead
on this Windows-mounted WSL filesystem is visible. The memory curve is the
maximum sampled sum of process-tree RSS, sampled about every 50 ms. It includes
interpreters and can count shared pages more than once; it is not unique memory,
a guaranteed peak, or an algorithmic space bound. Exact arithmetic still has a
supplied-start advantage. Runs are sequential and backend order rotates across
repetitions. Two repeats provide descriptive medians/ranges, not a broad
statistical performance study.

### Balanced variable-count sweep (November 6, 2026)

[`comparisons/2026-11-06-nvar/nvar_balanced.json`](comparisons/2026-11-06-nvar/nvar_balanced.json) contains **24 actual trials**: n=2..5,
three workflows, two repeats, k=0, absolute target `1e-6`, and a 60-second
per-trial wall limit. Every returned successful candidate was independently
reloaded and verified: **20/20** passed. See the
[PNG figure](comparisons/2026-11-06-nvar/nvar_balanced-k0.png), [editable SVG figure](comparisons/2026-11-06-nvar/nvar_balanced-k0.svg),
and [CSV data](comparisons/2026-11-06-nvar/nvar_balanced.csv).

| Variables n | Gram N | Exact IPM | GMP + projection | M2/CSDP + recovery |
| ---: | ---: | --- | --- | --- |
| 2 | 3 | 2/2 certified; 21.13 s | 2/2 certified; 11.89 s | 2/2 certified; 13.24 s |
| 3 | 6 | 2/2 certified; 49.71 s | 2/2 certified; 11.11 s | 2/2 certified; 12.08 s |
| 4 | 10 | 0/2; both timed out | 2/2 certified; 11.74 s | 2/2 certified; 12.96 s |
| 5 | 15 | 0/2; both timed out | 2/2 certified; 13.69 s | 2/2 certified; 16.05 s |

Times are medians of successful **end-to-end** runs. The numerical workflows
passed all eight trials each. The exact IPM passed four of eight and hit the
wall limit in the remaining four. This is evidence of a speed/scaling limitation
of this implementation under this budget, not a correctness failure or a proof
that it cannot solve n=4 or n=5 with more time.

Startup/import overhead is substantial: median solve/reconstruction time at
n=3 is about 37.51 s for exact IPM, 0.121 s for GMP, and 1.04 s for M2/CSDP.
At n=5, GMP uses about 0.426 s for solve/projection and M2 about 1.19 s for its
SOS workflow. These inner timings exclude common construction/audit and are
reported separately rather than substituted for full-workflow costs.

GMP uses **256-bit configured precision throughout this n=2..5 sweep** and
passes every exact audit. There is no observed n-driven precision explosion.
Sampled process-tree RSS is roughly 58-60 MiB for the exact workers, 60-62 MiB
for GMP plus its Python wrapper, and 155-161 MiB for M2 plus its Python wrapper
and backend. Interpreter/package costs dominate these small instances; the
exact-worker memory at n=4,5 is from incomplete solves and cannot be compared as
memory required to finish the task. These numbers establish no algorithmic
space advantage.

### Coefficient-scaling sweep

[`comparisons/2026-11-06-nvar/nvar_scaled.json`](comparisons/2026-11-06-nvar/nvar_scaled.json) contains **nine actual trials**, with
n=2,3,4 and k=6, so weights range from 1 to `10^6` and polynomial coefficients
reach `10^12`. There is one trial per workflow/case, a `1e-6` absolute target,
and a 60-second wall cap. GMP uses `lambdaStar=1e15`, internal tolerance `1e-30`,
and **288-bit** configured precision for all three variable counts. These
settings are recorded explicitly; this sweep does not claim that GMP defaults
would fail. M2/CSDP retains its package defaults and `RoundTol=3`.

| Variables | Exact IPM | GMP + projection | M2/CSDP + recovery |
| ---: | --- | --- | --- |
| 2 | Certified, 25.04 s | Certified, 19.83 s | Certified, 11.22 s |
| 3 | Cooperative time limit, 58.31 s total | Certified, 10.18 s | Certified, 9.31 s |
| 4 | Wall timeout, 60.04 s | Certified, 9.90 s | Certified, 9.47 s |

The worker's cooperative budget reserves 10 seconds of the outer wall cap for
startup/cleanup. The n=3 `resource_limit` error specifically reports time-budget
exhaustion, not a bit-budget or mathematical-invariant failure. All **seven**
successful saved candidates passed independent rechecking. The
[PNG figure](comparisons/2026-11-06-nvar/nvar_scaled-k6.png), [SVG](comparisons/2026-11-06-nvar/nvar_scaled-k6.svg), and
[CSV](comparisons/2026-11-06-nvar/nvar_scaled.csv) retain failures alongside successes.

This family does **not** demonstrate a certification failure of Macaulay2/CSDP,
even with this coefficient scaling. Its recovered Grams attain the exact trace
optimum on all three scaled cases. Together with the balanced sweep, it provides
a useful positive control against presenting the earlier rotated binary examples
as a general limitation of Macaulay2. Single-run times and startup effects are
not evidence that increasing n makes a solver faster.

### Longer four-variable diagnostic

[`diagnostics/nvar_long_budget/nvar_long_budget.json`](diagnostics/nvar_long_budget/nvar_long_budget.json) repeats the balanced n=4 case
with the same `1e-6` target and a larger 480-second wall cap, using the exact
solver alone. It **completes successfully in 286.68 seconds end to end**, with
764 iterations and exact objective gap `948/1076888075` (about `8.80e-7`). Its
own primal-dual certificate also passes. Thus the earlier n=4 timeouts reflect
the 60-second resource cap, not failure to solve this particular SDP correctly.
This is one diagnostic trial, not a replacement for the fixed-budget sweep.

Reproduce that diagnostic in the activated WSL environment:

```bash
python benchmarks/nvar_sos.py --variables 4 --solvers exact --digits 6 --repeats 1 --timeout 480 --no-plots --output benchmarks/scratch/my_nvar_long_budget.json
```

Reproduce the two plotted comparisons with new output names:

```bash
python benchmarks/nvar_sos.py --variables 2 3 4 5 --digits 6 --repeats 2 --timeout 60 --output benchmarks/scratch/my_nvar_balanced.json
python benchmarks/nvar_sos.py --variables 2 3 4 --scale-exponents 6 --digits 6 --repeats 1 --timeout 60 --sdpa-lambda 1e15 --output benchmarks/scratch/my_nvar_scaled.json
```

These measurements support no speed or certification advantage for the exact
IPM on this structured family. They establish functioning n-variable adapters,
an exact common audit, a reproducible scaling baseline, and a concrete performance
limit to improve. This conclusion is specific to this implementation, family,
representation, settings, and machine.

### Benchmark validation

The focused benchmark/adapter suite passes **46 tests on Windows and 46 on WSL**.
It includes the analytical optima and strict starts, false certificate rejection,
coefficient projection, M2 output parsing for larger matrices, failed/skipped-run
plot statistics, tampered saved candidates, and timeout cleanup of nested solver
processes. This is a focused suite, not a rerun of the full solver test suite.
All **36 saved successful candidates** across the pilot, balanced, scaled and
long-budget runs were reloaded and exactly reverified. The underlying optimizer
was not changed for this benchmark work. Plot spacing and cache handling were
adjusted after the early runs; their recorded source hashes remain unchanged.

```bash
python -m pytest tests/test_nvar_benchmark.py tests/test_macaulay2_audit.py tests/test_sdpa.py tests/test_benchmark_certification.py -q
python benchmarks/nvar_sos.py --check benchmarks/comparisons/2026-11-06-nvar/nvar_balanced.json
python benchmarks/nvar_sos.py --check benchmarks/comparisons/2026-11-06-nvar/nvar_scaled.json
python benchmarks/nvar_sos.py --check benchmarks/diagnostics/nvar_long_budget/nvar_long_budget.json
```

The initial integration pilot was excluded from controlled timing claims and
removed as superseded during organization. Its historical validation count above
includes eight certificates; the retained balanced, scaled and long-budget runs
contain 28 successful candidates. Final sweeps retain all trial outcomes, versions,
parameters, transcripts and candidates.

See the [README commands](../README.md#visual-n-variable-sos-benchmarks) for
environment activation, running new sweeps, regenerating plots, and certificate
reverification. Crosses in the runtime plots mean unsuccessful attempts, never
completed solves; missing executables are labelled separately as not run.

## Research assessment and controlled SOS experiments

**There is a reproducible certification advantage over the tested Macaulay2/CSDP
workflow. There is no demonstrated speed or memory advantage over tuned
SDPA-GMP. The present evidence does not yet establish a publishable new solver
result.** A focused study of formulation sensitivity, exact certification, and
rational bit growth is worth pursuing; a claim of general solver superiority is
not supported.

### The mathematical example and what optimization adds

For `M=10^k`, consider the expanded polynomial

```
g_M(x,y) = [M*(x+y)^2-(x-y)^2]^2 + (x^2-y^2)^2.
```

We pass its exact rational coefficients to `solveSOS` in the standard basis
`z=(x^2,xy,y^2)`, minimizing the Gram trace. Its entire Gram feasible set is
`G(t)=T.T*Q(t)*T`, where

```
T = [[1,2,1], [1,0,-1], [1,-2,1]]
Q(t) = [[M^2,0,t], [0,1-2*M-2*t,0], [t,0,1]]
-M <= t <= -M+1/2.
```

Coefficient matching gives this one-parameter affine family before imposing
positivity. The PSD conditions are `|t|<=M` and `1-2*M-2*t>=0`; their intersection
is the displayed interval. Invertibility of `T` preserves PSD and covers the full
transformed Gram family. The trace is `6*M^2-4*M+8-8*t`, so its exact minimum is
`6*M^2+4*M+4`. At `M=10^6`, this is **6000004000004**.

At this scale, all five expanded polynomial coefficients are integers below
`2^53` and are exactly representable in binary64 (checked by converting back to
exact rationals). Thus this example does not require coefficients that already
lose information merely from conversion to binary64. This observation alone
does not audit every intermediate transformation in the numerical backend.

The supplied start uses `t=-M+1/4`. Its middle pivot is `1/2` and the other
2-by-2 determinant is `M/2-1/16>0`, proving strict feasibility. Its trace is
**2 above the optimum**. Thus this experiment measures optimization and
certification after initialization. The start itself is already an SOS witness:
it would be misleading to claim that our solver discovers SOS feasibility from
scratch while Macaulay2 cannot. The rounded IPM improves that start and supplies
an exactly verified primal-dual gap, including `1e-35` in the GMP comparison.

### Controls beyond one failing default call

[`comparisons/2026-10-12-sos/research_controls.json`](comparisons/2026-10-12-sos/research_controls.json) contains **56 actual runs**:
seven coefficient scales and eight settings, each in a fresh Macaulay2 process.
All use Macaulay2 1.22 / CSDP 6.2.0. Full generated inputs and stdout/stderr are
in `comparisons/2026-10-12-sos/research_controls-raw/`; executable hashes are retained in the report.

Here **E** means a rational Gram matrix independently passes exact polynomial
identity and PSD checks; **F** means numerical feasibility is reported but rational
SOS reconstruction fails; **I** means a numerical dual-infeasible status and no
Gram matrix. Neither F nor I is an exact proof of non-SOS. E by itself does not
prove trace optimality. Normalization divides by `M^2`; the audit undoes it.

| Family and settings | k=0 | k=2 | k=4 | k=6 | k=8 | k=12 | k=20 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Rotated, trace, raw, RoundTol=3 | E | E | I | I | I | I | I |
| Rotated, feasibility, raw, RoundTol=3 | E | E | F | F | F | F | F |
| Rotated, trace, normalized, RoundTol=3 | E | E | E | F | F | F | F |
| Rotated, feasibility, normalized, RoundTol=3 | E | E | F | F | F | F | F |
| Rotated, trace, raw, RoundTol=20 | E | E | I | I | I | I | I |
| Rotated, feasibility, normalized, RoundTol=20 | E | E | F | F | F | F | F |
| Original, trace, raw, RoundTol=3 | E | E | E | E | E | E | E |
| Original, feasibility, raw, RoundTol=3 | E | E | F | F | F | F | F |

Totals: 22 exact SOS successes, 24 reconstruction failures following numerical
feasibility, and 10 numerical dual-infeasible statuses. For example, the normalized
rotated `k=6` feasibility run reaches `rounding step #31`, then prints
`rounding failed, returning real solution`. Increasing RoundTol changes the
starting reconstruction precision; it does not increase CSDP arithmetic precision.

Normalization rescues **SOS certification** for the rotated `k=4` trace call,
but its original-unit trace error is `65759/20480` (about 3.21), so it does not
rescue high-accuracy optimization. Undoing the variable change rescues the trace
workflow at every tested scale: its trace error is zero through `k=12`, then
`1/5` at `k=20`. These positive controls prevent interpreting a particular
numerical failure as an unavoidable limitation of all floating-point approaches.
Feasibility-only calls are not penalized for nonoptimal trace values.

The exact solver's successful optimizations at rotated `k=6,12` are independently
certified in `comparisons/2026-10-12-sos/rotated_exact.json`; the `k=6` repeated `1e-35` results are in
`comparisons/2026-10-12-sos/gmp_comparison.json`. We do not imply that every exponent in this new control
sweep has also been optimized by the exact solver.

### Rounding enabled a complete certified solve under matched bit limits

`diagnostics/rounding/rounding_completion.json` (WSL) and `diagnostics/rounding/rounding_completion_windows.json` compare
the same solver with iterate rounding enabled/disabled. Both variants receive
the same strict start, `1e-12` absolute target, 20,000-bit entry guard, 20,000-step
cap, and cooperative 60-second limit. Parameter compression remains enabled in
both. These are four runs per platform, not repeated timing trials.

| Case | Rounded result | Completed iterations | Maximum stored matrix size (bit proxy) | Maximum observed object size (bit proxy) | Unrounded result |
| --- | --- | ---: | ---: | ---: | --- |
| `sqrt2` | Exact certificate | 569 | 203 | 3009 | Bit guard exceeded after 2 completed iterations |
| `rotated_sos_6` | Exact certificate | 576 | 688 | 15323 | Bit guard exceeded after 1 completed iteration |

The iteration/bit outcomes agree across Windows and WSL. All four saved rounded
certificates were independently rechecked from disk. Per-iteration bit records
and failure reasons are retained; unrounded runs fail the resource guard, not a
mathematical correctness check. Raising the guard could allow further progress.
The result isolates the practical benefit of iterate compression within this
implementation. These bit counts sum entry encoding sizes for each observed
matrix/vector; they are neither largest-entry bit counts nor total allocated
memory or peak RSS. This experiment does not compare rounding against SDPA-GMP.

The updated Macaulay2 audit tests and the exact reconstruction baseline tests
passed together: **8 passed**. This includes new tests for undoing normalization,
distinguishing failed reconstruction from infeasibility, and transmitting control
options. The optimizer was unchanged during this control sweep; the earlier full
suite result below is retained rather than described as a new full-suite run.

### What could become a publishable contribution

Exact SOS certification is established work. Peyrl and Parrilo's
[2008 numeric-symbolic method](https://www.mit.edu/~parrilo/pubs/files/PeyrlParrilo-ComputingSumOfSquaresDecompositionsWithRationalCoefficients.pdf)
combines numerical solutions and rational reconstruction. The
[Macaulay2 package paper](https://arxiv.org/abs/1812.05475) explicitly builds on
that approach. [RealCertify](https://arxiv.org/abs/1805.02201) is another hybrid
exact-certification implementation. Macaulay and Papp's
[dual-certificate framework](https://puremath.no/Contributed%20MEGA/papers/MEGA_2021_paper_46.pdf)
also constructs rational SOS certificates from numerical optimization. These
methods are related work, not additional baselines we have run here.

The [de Klerkâ€“Vallentin paper](https://arxiv.org/abs/1507.03549v2) supplies the
Turing-model motivation and claims polynomial-time complexity under geometric
hypotheses; its arXiv v2 supporting estimates have the issues audited above. It
does not establish an empirical speedup over SDPA-GMP. Our implementation's local
rounding and parameter compression differ from the printed procedure, so a full
complexity theorem for this code still requires a separate proof.

A defensible proposed contribution is a reproducible, certificate-audited study
of rational IPM rounding across conditioning, formulation and requested accuracy,
with an explicitly justified local rounding implementation. What is established
now is a useful small-instance case study and software artifact. What still
needs to be demonstrated before claiming a publishable research result:

1. A precise novelty comparison and proof for any claimed algorithmic improvement,
   including the implemented rounding and parameter update rules.
2. A broader corpus with larger Gram matrices, multiple affine-kernel dimensions,
   and application-derived instances. The present difficult SOS family has only
   one free Gram parameter and an analytical solution.
3. Current-version and tuned baselines, including numerical-plus-exact-repair
   workflows. These controls use the installed Ubuntu Macaulay2 1.22; newer
   Macaulay2, MOSEK and specialized certification packages were not tested.
4. Separate costs for finding a strict start, optimization, and certification;
   distinguish feasibility, approximate optimization, and exact certified bounds.
5. Repeated performance measurements and ablations separating iterate rounding,
   path-parameter compression and exact linear algebra. A bounded-bit experiment
   is not by itself a peak-memory or speed advantage over an arbitrary-precision
   floating solver.

Publication is a plausible direction, not an outcome established by these
experiments. The tuned GMP results below rule out advertising the current Python
prototype as faster on this corpus. They do not negate the observed robustness
contrast with the particular CSDP workflows above.

### Reproduce the demonstration

See the [README's short Windows demonstration](../README.md#a-short-demonstration-on-this-windows-machine)
for exact PowerShell commands, certificate verification, and the optional Linux
terminal instructions. To rerun the controls from PowerShell in the repository:

```powershell
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/research_controls.py
```

## October 12 update: actual Macaulay2 and SDPA-GMP runs

The newer WSL experiments below supersede the earlier statements that Macaulay2
and SDPA-GMP were unavailable. The original Windows experiments are retained
later in this report with their original settings and scope.

Macaulay2 1.22, CSDP 6.2.0 and standard SDPA 7.3.16 were installed from Ubuntu
24.04 packages. The user's `sdpa-gmp-7.1.3.src.20150320.tar.gz` was compiled with
GCC 13.3.0, GMP 6.3.0 and C++11. Its only source change increases the hard-coded
matrix output precision from 12 to 200 decimal places. The optimizer is unchanged.
The configure metadata calls itself 7.1.2, although the archive directory is 7.1.3;
the archive and executable hashes in `sdpa-gmp-build-info.txt` identify the build
unambiguously. The patch and reproducible build script are retained alongside it.

Final validation: the full Windows suite passed with **138 passed, 1 skipped**
in 645.07 seconds. The skipped POSIX process-group timeout test passed under WSL,
along with all 13 SDPA adapter tests. Thus all 139 distinct tests were exercised
successfully across the two platforms. Coverage includes the new transformed SOS
family, independent Macaulay2 Gram audits, rejection of indefinite reconstructed
candidates, configurable SDPA settings, and wrapper/child timeout cleanup.

### Macaulay2 results

`comparisons/2026-10-12-sos/macaulay2_results.json` records fresh processes, settings, executable hashes,
transcripts, and independent Python audits of returned rational Gram matrices.
These are actual `solveSOS` calls with `TraceObj=>true`, the fixed column basis
`(x^2,xy,y^2)`, and default reconstruction settings.

| Polynomial | Macaulay2 / CSDP 6.2.0 | This solver |
| --- | --- | --- |
| Original `f_M`, k=0,6,12 | Valid exact SOS, trace optimum attained | Exact certified results |
| Original `f_M`, k=20 | Valid exact SOS; trace error `1/5` | Exact gap below `1e-35` in Windows report |
| Transformed `g_M`, k=0 | Valid exact SOS, trace optimum attained | Strict start and analytical optimum checked in tests |
| Transformed `g_M`, k=6,12 | Reports dual infeasibility; no Gram matrix/SOS returned | Exact gap below `1e-20`; certificates saved |
| Transformed `g_M`, k=20 | Reports dual infeasibility; no Gram matrix/SOS returned | Feasible start checked; optimization not benchmarked |

Here `g_M(x,y)=f_M(x+y,x-y)`. For example, with `M=10^6`:

```
g_M = 999998000002*x^4 + 3999999999996*x^3*y
    + 6000004000004*x^2*y^2 + 3999999999996*x*y^3
    + 999998000002*y^4.
```

Set `T=[[1,2,1],[1,0,-1],[1,-2,1]]`. Congruence `T.T*Q(t)*T` transfers the
strict feasible witness from the original family. The entire Gram segment is
transferred because `T` is invertible. Its trace is
`6*M^2-4*M+8-8*t`, minimized at `t=-M+1/2`, giving `6*M^2+4*M+4`.
Thus the construction proves feasibility and the optimum independently of solver
statuses. `comparisons/2026-10-12-sos/rotated_exact.json` stores the successful `1e-20` runs for k=6,12.

This is useful evidence of formulation sensitivity. Reversing the substitution
makes CSDP succeed. It is **not** an unavoidable failure of floating-point SOS
methods, nor evidence that every Macaulay2 backend/configuration fails.

The installed Macaulay2/SDPA interface failed the small original control and
raised interface errors after divergent numerical output on larger cases.
Those transcripts are retained and labelled `interface_or_solver_error` where
appropriate. They are not used for a clean backend performance claim. MOSEK and
newer Macaulay2 versions have not been tested.

### SDPA-GMP methodology

The retained paired comparison uses tuned `lambdaStar=1e25` and internal
stopping tolerance `1e-65`. Superseded default-scale and tuning pilots were
removed during organization. Their unsuccessful default settings are not used
to claim a fundamental limitation of arbitrary precision. Native RSS in the
retained comparison uses GNU time, rather than the earlier smoke runs' Python
child resource accounting.

The main comparison runs both implementations on the same WSL platform with
Python 3.12.3, SymPy 1.14.0 and gmpy2 2.3.2, three fresh processes per case/solver.
The **audit target is absolute `1e-35`** for both. GMP uses tighter internal
relative stopping tolerances because the objectives can be of order `1e24`.
Settings, raw output and original-data residuals are retained.

GMP also receives a timed rational projection onto the original affine equalities,
followed by the same exact primal-dual certificate checker. This step does not use
the known optimum and only succeeds if both PSD cones and the exact absolute gap
pass. A printed numerical matrix's tiny equality residual is not counted as a
fundamental obstacle to obtaining an exact certificate. Native solve time and
projection/certification time are both recorded; successful projected certificates
are portable JSON files.

Times exclude Python imports; exact solve time includes its built-in certificate
check. GMP native time includes process launch and file I/O. Python peak RSS
includes libraries/interpreter; native GMP peak RSS is measured separately by
GNU time. The Python wrapper used for GMP certification is also measured, so a
native-only number should not be presented as the memory of the complete
certificate-producing Python workflow. The exact solver receives a strict start,
whereas GMP initializes itself. All matrices here are only 2x2 or 3x3.

All **18/18** trials pass the original-data numerical audit, and all nine exact
results plus all nine projected GMP results pass the exact certificate checker.
These 18 exported certificates and the two earlier transformed-case certificates
were rechecked from disk independently of the optimization runs.

| Case | Exact solver median seconds | GMP native median seconds | GMP + exact certification median seconds |
| --- | ---: | ---: | ---: |
| `sqrt2` | 11.737 | 0.049 | 0.051 |
| `sos_12` | 30.458 | 0.046 | 0.051 |
| `rotated_sos_6` | 58.273 | 0.163 | 0.167 |

Medians use three trials. There is observable launch/I/O timing variation, so
these are small-case measurements, not a broad statistical performance study.
**There is no speed improvement over GMP: GMP is substantially faster here, even
including exact certificate reconstruction.** Native GMP peaks at about 2.25 MiB;
the exact Python worker and the Python wrapper used to certify GMP each report
about 85.5 MiB. These measurements do not establish an algorithmic memory advantage
for the rational IPM; runtime/interpreter costs dominate these tiny examples.

After those timings were recorded, process cleanup was strengthened so a timeout
also kills the solver child of a wrapper on POSIX. The redundant certificate smoke
check was removed; regression tests cover this behavior. Historical benchmark
reports retain the source hashes from their actual run.

Reproduce from PowerShell in this repository:

```powershell
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/macaulay2.py --backends CSDP SDPA
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/run.py --digits 35 --repeats 3 --sdpa-settings-digits 65 --sdpa-lambda 1e25 --solvers exact SDPA-GMP --sdpa-gmp tmp/sdpa-gmp/sdpa_gmp --cases sqrt2 sos_12 rotated_sos_6 --output benchmarks/comparisons/my_run/gmp_comparison.json
```

For a rebuild (the downloaded source archive is still required):

```powershell
wsl -d Ubuntu-24.04 -- bash benchmarks/build_sdpa_gmp.sh /mnt/c/Users/eleme/Downloads/sdpa-gmp-7.1.3.src.20150320.tar.gz
```

## Earlier Windows experiments (October 9)

Experiments ran on Windows 11 with Python 3.13.12, SymPy 1.14.0, gmpy2 2.3.2,
CVXPY 1.9.3, Clarabel 0.11.1 and SCS 3.3.1. Standard SDPA was the user's
Windows 7.3.9 executable from `sdpam-7.3.9-windows.zip`.

These are small constructed tests. They demonstrate particular accuracy and
conditioning failures, not superiority on all SDPs. The floating solvers are much
faster on the easy cases at ordinary accuracy. SDPA-GMP had not yet been compiled
when these older reports were generated. See the October 12 results above for
the actual GMP comparison; no speedup over GMP has been demonstrated.

## Exact high-accuracy results

`comparisons/2026-10-09-floating-point/results.json` records an absolute requested gap of `1e-35`:

| Case | Exact certified gap (display rounded) | Equality residual | Additional check |
| --- | ---: | ---: | --- |
| `sqrt2` | `9.8831e-36` | 0 | Optimum bracket contains `-2*sqrt(2)` |
| `hidden_gap` | `9.8831e-36` | 0 | Resolves a `1e-30` objective difference lost in binary64 |
| `sos_12` | `9.9129e-36` | 0 | Exact polynomial identity and PSD Gram matrix |
| `sos_20` | `9.9129e-36` | 0 | Exact polynomial identity and PSD Gram matrix |

The displayed numbers are approximations of rational bounds; acceptance uses
exact comparisons. The optimizer returns both primal and dual feasible matrices,
so a small objective difference is not merely agreement with a presumed answer.
The tests separately exercise `1e-50` and `1e-100` targets with an irrational optimum.

Validation: the full 118-test suite passed, followed by nine adapter/serialization
tests after additions (five overlap the full run), for **122 distinct passing
tests**. Coverage includes 500 seeded continued-fraction checks, independent
principal-minor PSD comparisons, both Newton linear systems, redundant and nearly
dependent constraints, dense congruence transformations, invalid inputs, resource
limits, certificate tampering, exact polynomial expansion and 100-digit accuracy.

## SOS failures at ordinary accuracy

For `M=10^k`, use

```
f_M = M^2*x^4 + (1-2*M)*x^2*y^2 + y^4
    = (M*x^2-y^2)^2 + (x*y)^2.
```

The chosen basis is `(x^2,xy,y^2)`. Minimize the trace of its coefficient-matching
Gram matrix. A strict feasible witness is

```
[[M^2, 0, -M+1/4], [0, 1/2, 0], [-M+1/4, 0, 1]].
```

Its nontrivial 2x2 principal block has determinant `M/2-1/16 > 0`, and its middle
diagonal is positive. The exact minimum trace is `M^2+1`. Therefore infeasibility
reports for these instances cannot be mathematical certificates of infeasibility.

`comparisons/2026-10-09-floating-point/ordinary_accuracy.json` and `comparisons/2026-10-09-floating-point/sdpa_results.json` request tolerance `1e-6`:

| Case | Clarabel | SCS | Standard SDPA 7.3.9 |
| --- | --- | --- | --- |
| `sqrt2` | `optimal`; passes numerical audit | `optimal`; passes | `pdOPT`; passes |
| `sos_0` | `optimal`; passes | `optimal`; passes | `pdOPT`; passes |
| `sos_6` | `optimal`; objective error about 0.706 | `optimal`; equality residual about 9421 | `pFEAS_dINF`; fails audit |
| `sos_12` | `infeasible` | `infeasible_inaccurate` | `pFEAS_dINF`; fails audit |
| `sos_20` | `infeasible` | `infeasible_inaccurate` | `pFEAS_dINF`; fails audit |

`pFEAS_dINF` is SDPA's reported status in its own primal/dual convention. This
repository maps that convention explicitly; all candidate matrices are audited
in the original minimization problem. Raw SDPA inputs, settings, stdout, stderr
and result files are retained beside the relocated reports. JSON rows retain
their original paths; use ORGANIZATION.json to resolve the moves. Separate report
directories and accuracy labels prevent runs at different tolerances from
overwriting one another's raw evidence.

An `optimal` label need not mean a small *absolute* error in an objective of order
`1e12`. Solver stopping tests combine scaling, relative errors and feasibility
criteria. We report those failures against our stated absolute audit; we do not
claim the labels alone violate the solvers' documented stopping rules. The larger
cases show failures to find a feasible solution as well as loss of accuracy.

For `M=10^20`, conversion to binary64 also changes the exact middle coefficient
`1-2*M`. For `M=10^12`, that particular integer coefficient is representable but
the severe Gram-matrix conditioning remains. Preconditioning or another monomial
basis can change outcomes substantially. These experiments intentionally retain
the stated formulation; they do not establish unavoidable floating-point failure
after every possible reformulation.

At the time of these Windows experiments, Macaulay2, CSDP, and MOSEK had not been
run on these polynomials. An
AMPL/MOSEK command-line driver was found, but it is not the native SDP interface
used by this benchmark. `macaulay2_cases.m2` supplies the same Gram basis and
`TraceObj=>true` to test configured Macaulay2 backends and exact SOS reconstruction.
Standard SDPA is one backend listed in the Macaulay2 documentation; testing its
executable directly is not testing Macaulay2's full preprocessing/reconstruction.

## What rounding improves here

`diagnostics/rounding/ablation.json` compares the same short-step implementation with and without
iterate rounding, both with compact path parameters and a 20,000-bit per-entry
guard. It deliberately caps the experiment at six iterations; neither run is
presented as an optimization result.

| Completed iteration | Stored matrix bits, rounded | Stored matrix bits, unrounded |
| --- | ---: | ---: |
| 1 | 23 | 87 |
| 2 | 33 | 1,441 |
| 3 | 31 | Guard exceeded before completion |
| 6 | 31 | Not reached |

This is direct evidence that the paper's compression idea prevents rapid rational
bit growth in this example. It is not a comparison with fixed-precision GMP
arithmetic or a universal memory bound. Observed matrix bits exclude other
temporary allocations and differ from process peak memory.

## Reproduction and performance interpretation

```powershell
.\.venv\Scripts\Activate.ps1
python -m pytest -q
python benchmarks/run.py --digits 35 --repeats 3
python benchmarks/run.py --digits 6 --solvers CLARABEL SCS --cases sqrt2 sos_0 sos_6 sos_12 sos_20 --output benchmarks/comparisons/my_run/ordinary_accuracy.json
python benchmarks/run.py --digits 6 --solvers SDPA --sdpa C:/path/sdpa.exe --cases sqrt2 sos_0 sos_6 sos_12 sos_20 --output benchmarks/comparisons/my_run/sdpa_results.json
python benchmarks/ablation.py
```

The initial reports contain one trial per solver/case. Their times are diagnostic,
not a statistical speed ranking; development/test activity occurred during some
initial runs. Exact and numerical backends also have different initialization
costs. The optional repeat count supports subsequent controlled studies.

Peak RSS for Python workers includes interpreter/library imports. In these older
reports, native SDPA and SDPA-GMP child peak RSS were not measured; null entries
must not be interpreted as zero memory. SDPA-GMP was explicitly skipped.
Both floating comparisons and the proposed SDPA-GMP adapter must be assessed at
matched, *achieved* accuracy before making performance claims.
