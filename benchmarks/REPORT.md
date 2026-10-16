# Validation and comparison results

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

[`research_controls.json`](research_controls.json) contains **56 actual runs**:
seven coefficient scales and eight settings, each in a fresh Macaulay2 process.
All use Macaulay2 1.22 / CSDP 6.2.0. Full generated inputs and stdout/stderr are
in `research_controls-raw/`; executable hashes are retained in the report.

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
certified in `rotated_exact.json`; the `k=6` repeated `1e-35` results are in
`gmp_comparison.json`. We do not imply that every exponent in this new control
sweep has also been optimized by the exact solver.

### Rounding enabled a complete certified solve under matched bit limits

`rounding_completion.json` (WSL) and `rounding_completion_windows.json` compare
the same solver with iterate rounding enabled/disabled. Both variants receive
the same strict start, `1e-12` absolute target, 20,000-bit entry guard, 20,000-step
cap, and cooperative 60-second limit. Parameter compression remains enabled in
both. These are four runs per platform, not repeated timing trials.

| Case | Rounded result | Completed iterations | Largest stored iterate entry (bits) | Largest observed matrix entry (bits) | Unrounded result |
| --- | --- | ---: | ---: | ---: | --- |
| `sqrt2` | Exact certificate | 569 | 203 | 3009 | Bit guard exceeded after 2 completed iterations |
| `rotated_sos_6` | Exact certificate | 576 | 688 | 15323 | Bit guard exceeded after 1 completed iteration |

The iteration/bit outcomes agree across Windows and WSL. All four saved rounded
certificates were independently rechecked from disk. Per-iteration bit records
and failure reasons are retained; unrounded runs fail the resource guard, not a
mathematical correctness check. Raising the guard could allow further progress.
The result isolates the practical benefit of iterate compression within this
implementation. Observed matrix-entry bits are not total allocated memory or
peak RSS, and this experiment does not compare rounding against SDPA-GMP.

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

The [de Klerk–Vallentin paper](https://arxiv.org/abs/1507.03549v2) supplies the
Turing-model motivation and a polynomial-time result under geometric hypotheses;
it does not establish an empirical speedup over SDPA-GMP. Our implementation's
local rounding and parameter compression differ from the printed procedure, so
the published global complexity theorem cannot simply be asserted for this code.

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

`macaulay2_results.json` records fresh processes, settings, executable hashes,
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
statuses. `rotated_exact.json` stores the successful `1e-20` runs for k=6,12.

This is useful evidence of formulation sensitivity. Reversing the substitution
makes CSDP succeed. It is **not** an unavoidable failure of floating-point SOS
methods, nor evidence that every Macaulay2 backend/configuration fails.

The installed Macaulay2/SDPA interface failed the small original control and
raised interface errors after divergent numerical output on larger cases.
Those transcripts are retained and labelled `interface_or_solver_error` where
appropriate. They are not used for a clean backend performance claim. MOSEK and
newer Macaulay2 versions have not been tested.

### SDPA-GMP methodology

`gmp_pilot.json` records default initial-scale experiments. At `lambdaStar=1e4`,
GMP succeeded on small controls but stopped after tiny steps on large cases.
`gmp_tuned_pilot.json` shows that `lambdaStar=1e25` and internal stopping tolerance
`1e-65` overcome those failures on the tested cases. Its native memory values came
from Python's child resource accounting, which includes a pre-exec Python footprint;
use the subsequent GNU-time measurements in `gmp_comparison.json` for native RSS.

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
also kills the solver child of a wrapper on POSIX. `gmp_cleanup_check.json` is a
successful certificate smoke check of that change, not an additional timing
trial. Benchmark reports retain the source hashes from their actual run.

Reproduce from PowerShell in this repository:

```powershell
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/macaulay2.py --backends CSDP SDPA
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/run.py --digits 35 --repeats 3 --sdpa-settings-digits 65 --sdpa-lambda 1e25 --solvers exact SDPA-GMP --sdpa-gmp tmp/sdpa-gmp/sdpa_gmp --cases sqrt2 sos_12 rotated_sos_6 --output benchmarks/gmp_comparison.json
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

`results.json` records an absolute requested gap of `1e-35`:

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

`ordinary_accuracy.json` and `sdpa_results.json` request tolerance `1e-6`:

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
and result files are retained at the paths in each JSON row. Separate report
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

`ablation.json` compares the same short-step implementation with and without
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
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe benchmarks/run.py --digits 35 --repeats 3
.\.venv\Scripts\python.exe benchmarks/run.py --digits 6 --solvers CLARABEL SCS --cases sqrt2 sos_0 sos_6 sos_12 sos_20 --output benchmarks/ordinary_accuracy.json
.\.venv\Scripts\python.exe benchmarks/run.py --digits 6 --solvers SDPA --sdpa C:/path/sdpa.exe --cases sqrt2 sos_0 sos_6 sos_12 sos_20 --output benchmarks/sdpa_results.json
.\.venv\Scripts\python.exe benchmarks/ablation.py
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
