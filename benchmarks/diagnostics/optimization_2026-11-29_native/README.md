# Native exact arithmetic optimization study — November 29, 2026

This study compares the solver immediately before this change, the new code
with GMP rationals, and the new code with FLINT exact rational matrices. It is
an implementation comparison on Windows, separate from the earlier WSL
SDPA-GMP/Macaulay2 comparisons. The measured source is archived with each study.

## Results

**All 76 passes certified.** Across all three variants, each case returned the
same exact primal/dual solution, gap, iteration counts, and observed bit-size
statistics. The pre-change checker independently accepted all 58 new-code
certificates. For each new backend, all **1,945 core iteration records** and
**20 exact matrix snapshots** matched the earlier audit, excluding timings.
The five-variable case has final certificate checks, not a full iteration audit.

The code changes reduced median process CPU time by **1.06–1.91×** with the
same GMP backend. Adding FLINT brought the combined CPU improvement over the
pre-change GMP solver to **1.56–2.61×** on these six cases. Wall-clock gains were
less consistent. For the largest tested SOS case, median wall time fell from
**126.07 to 69.39 seconds (1.82×)** with FLINT.

![Runtime comparison: wall and process CPU time](overview.png)

Median unprofiled **wall seconds**, three solves per entry:

| Case | Before GMP | New GMP | New FLINT |
| --- | ---: | ---: | ---: |
| `sqrt2` | 2.74 | 2.64 | 1.59 |
| `offcenter_trace` | 2.96 | 2.02 | 3.15 |
| `dense_0` | 22.97 | 23.32 | 15.80 |
| `rotated_sos_6` | 7.09 | 5.12 | 6.86 |
| `quartic_n3_k0` | 14.85 | 6.79 | 10.70 |
| `quartic_n5_k0` | 126.07 | 96.00 | 69.39 |

Median unprofiled **process CPU seconds**, with combined before-GMP/new-FLINT ratio:

| Case | Before GMP | New GMP | New FLINT | Combined CPU speedup |
| --- | ---: | ---: | ---: | ---: |
| `sqrt2` | 2.62 | 1.61 | 1.33 | 1.98× |
| `offcenter_trace` | 2.84 | 1.72 | 1.64 | 1.73× |
| `dense_0` | 21.86 | 20.64 | 14.02 | 1.56× |
| `rotated_sos_6` | 6.66 | 4.75 | 3.66 | 1.82× |
| `quartic_n3_k0` | 12.03 | 6.30 | 4.61 | 2.61× |
| `quartic_n5_k0` | 114.67 | 92.17 | 65.39 | 1.75× |

The wall-time regressions are retained. Several FLINT trials spent substantial
wall time outside process CPU time: for example, the three-variable case's
medians were 10.70 wall seconds and 4.61 CPU seconds. Scheduling or other shared
workstation effects are plausible explanations, not established causes. These
data support reduced CPU work but not a universal wall-time backend ranking.
A publication performance study should use an otherwise idle host and
interleaved/randomized repeated trials. Neither these Windows solve timings nor
their ratios establish competitiveness with the earlier WSL external solvers.

Separate comparisons: [code changes](code_comparison/comparison.png),
[FLINT effect](backend_comparison/comparison.png), and
[combined change](combined_comparison/comparison.png). Each folder also includes
exact timing samples in JSON, a Markdown table, and an SVG figure.

## Remaining bottlenecks

![Post-change profiles by stage](bottlenecks.png)

The largest case's GMP profile attributes **68.6%** of time to Newton steps;
exact LU factor construction takes 49.70 of 143.51 profiled seconds. FLINT
reduces the Newton linear solves to about 4.01 seconds in its 100.23-second
profile, but moves the main cost to Hessian assembly and matrix conversion.
These cumulative function times overlap; they are not additive percentages.

| Work in five-variable FLINT profile | Cumulative seconds | Fraction of profiled solve |
| --- | ---: | ---: |
| `trace_gram`: Hessian assembly, including packing and multiplication | 30.03 | 30.0% |
| `bit_statistics`: entry scans and integer conversion | 12.71 | 12.7% |
| `diophantine`: continued fractions | 9.31 | 9.3% |
| All rounding, including continued fractions | 18.84 | 18.8% |
| Initial affine geometry construction | 5.83 | 5.8% |

The next optimization priorities are reducing Hessian packing/copying and
testing assembly that exploits basis sparsity against the current dense FLINT
batch, then avoiding repeated bit scans of the same unchanged internal matrix.
Keep the same guards when reusing measured bit sizes. FLINT Hessian assembly
itself is not uniformly faster: its profiled cumulative time here exceeds the
GMP assembly's 15.11 seconds, despite the overall FLINT improvement. Native
compiled arithmetic does not automatically overcome dense packing overhead.

The dense congruence case has a different bottleneck: with FLINT, rounding is
69.5% of the profile and continued fractions alone are 28.3%. A native-integer
implementation of the same continued-fraction recurrence is worth testing
there. These results do not justify replacing exact rounding with an
approximate algorithm as the first response. The 320–780 short-step iterations
also remain unchanged; faster kernels do not remove that algorithmic cost.

The profile percentage selector was corrected after measurements to distinguish
the top-level `solver.py:solve` from the new `ExactFactorization.solve`. Raw
profiles/timings and the optimizer were unchanged, and all iteration figures
were regenerated. The source archives preserve the measured driver; the final
validation reports therefore list only `benchmarks/profile_solver.py` as a
working-source difference. The new chart-attribution regression tests cover
both function orders and Windows/Unix-style paths.

## What changed

- Keep iterates, Newton directions, and intermediate matrices in SymPy's QQ
  `DomainMatrix` representation. Convert to symbolic matrices at the public API,
  callback, and independent certificate/audit boundaries.
- Evaluate all original equality constraints in one exact matrix map, including
  redundant constraints. Check positive definiteness and entry bit sizes on
  native entries, retaining the existing guards.
- Solve Newton systems directly instead of forming the whole system inverse.
  GMP/Python reuse exact LU factors; FLINT uses its compiled exact solve.
- Cache matrix-dependent Newton data for one current iterate. A changed barrier
  parameter or objective recomputes the right-hand side. A changed iterate
  invalidates the workspace; public mutable Matrix inputs do not reuse it.
- With FLINT, use compiled dense matrix operations, including batched Hessian
  trace products. This remains rational arithmetic, not finite precision.

The Newton equations, two steps per iteration, parameter schedule, continued
fractions, rounding budget, centrality checks, and final certificate criteria
are unchanged. The full inverse of the iterate is still needed by this method;
the avoided inverse is that of the Newton linear system.

## Regression checks

The full suite passed with both GMP and FLINT: **265 passed, 1 skipped** in
each run, including 50- and 100-digit targets. The skipped test requires a
POSIX process group and is not applicable to native Windows. A subsequently
added test of explicit backend-comparison opt-in passed in a 27-test profiling
run. After the chart correction, all 29 profiling tests passed; the current
suite has 269 collected cases. The Python-rational fallback
passed all 168 selected exact arithmetic, geometry, matrix, correction-note,
and profiling tests. Test durations are not solver benchmarks; the two full
test suites ran concurrently before the sequential measurements started.

New regressions exercise pivoting, multiple right-hand sides, factor reuse,
zero-dimensional systems, changed objectives and barrier parameters, rejected
stale workspaces, mutable public inputs, redundant original equalities, large
integers, singular PSD matrices, and equality of native/public rounding.

Passing finite tests is evidence for these changes, not a proof that all SDPs
are supported. The strictly feasible starting-point requirement and existing
limits on feasibility detection and the Turing-complexity claim still apply.

## Measurement protocol

The six cases include both Newton formulations, a noncentral start, a dense
rational congruence, a scaled rotated SOS example, and balanced quartic SOS
problems with three and five polynomial variables (Gram dimensions 6 and 15).
Every run uses absolute objective gap `1e-6`, at most 20,000 iterations,
20,000 bits per numerator/denominator, and a cooperative 600-second limit.
All inputs supply a strictly feasible rational starting matrix.

For each case/backend, three unprofiled solves run in one fresh worker process.
Cases and backends run sequentially; SymPy's expression cache is cleared before
each pass. Medians and observed min/max describe this small local experiment,
not confidence intervals. Solve time includes geometry construction and the
solver's final certificate check. Imports, problem construction, plotting, and
the harness's additional independent recheck are excluded. A lightweight
iteration callback is present on both sides.

Backends run in fixed order (before GMP, after GMP, after FLINT), not randomized
order. Both wall time and process CPU time are retained. This is a shared
workstation; a large wall/CPU discrepancy or overlapping ranges should temper
claims about small runtime differences.

New versions additionally receive a separate `cProfile` pass. The core five
cases also receive an expensive independent audit of every Newton equation and
rounding step. The five-variable case has final certificate checking but no
full iteration audit. Profile and audit times never enter the speedup medians.
The Python profiler can distort relative costs, particularly when comparing
Python loops with compiled FLINT calls; use profiles to locate work and the
unprofiled passes to judge runtime.

The reference optimizer is from commit
`103cd4cce68ff9b1a5a720e6a1ca31aa48f2f434`. Both versions use the same updated
profiling driver, which accepts either native or symbolic internal matrices.
`manifest.json` records commands, selected backends, versions, and archive hashes.
The FLINT installation was isolated under `tmp/flint-native`; the existing
virtual environment was not changed.

## Where to find the evidence

| Directory or file | Contents |
| --- | --- |
| `overview.png` / `.svg`, `overview.csv` | All three versions, wall and CPU medians, with observed ranges in the figure |
| `bottlenecks.png` / `.svg`, `bottlenecks.json` | Disjoint stage shares and detailed cumulative/self-time records |
| `before_gmp/` | Pre-change solver: three baseline passes per case |
| `after_gmp/` | New solver with GMP: baselines, profiles, and core-case audits |
| `after_flint/` | New solver with FLINT: same protocol |
| `code_comparison/` | Same-backend code speedup: JSON, Markdown, PNG and SVG |
| `backend_comparison/` | Additional FLINT effect on the new code |
| `combined_comparison/` | Pre-change GMP versus new FLINT |
| `validation-after_*.json` | Original-checker certificate rechecks and exact audit comparisons |
| `before_source.zip`, `after_source.zip` | Source used by the measurements |
| `tests-*.txt` | Saved regression results |

Each case folder contains its summary and exact certificate files. Profiled
cases also contain `solver.prof`, `profile.txt`, and `functions.csv`; audited
cases contain iteration JSONL/CSV, selected exact matrix snapshots, and
`rounding.png`/`.svg`. The bit-size plots show an encoding proxy, not RAM usage.
No new process-memory or external-solver comparison is claimed by this study.

## Reproduce

Activate the environment in the project directory. In Git Bash on Windows:

```bash
source .venv/Scripts/activate
# One-time installation if these extras are not installed:
python -m pip install -e ".[test,benchmark,gmp,flint]"

# A new profile of the current solver, with a fresh output directory:
SYMPY_GROUND_TYPES=flint python benchmarks/profile_solver.py --cases sqrt2 quartic_n3_k0 --digits 6 --repeats 3 --max-seconds 600 --output benchmarks/diagnostics/my_flint_profile

# Full before/after study; restore the archived reference, not the current code:
python -m zipfile -e benchmarks/diagnostics/optimization_2026-11-29_native/before_source.zip tmp/native_reference_recheck
python benchmarks/run_native_optimization.py --reference-source tmp/native_reference_recheck --output benchmarks/diagnostics/my_native_comparison --flint-path .venv/Lib/site-packages
```

The runner explicitly chooses GMP/FLINT for each child process. In PowerShell,
activate with `.\.venv\Scripts\Activate.ps1`; for the single-profile command,
set `$env:SYMPY_GROUND_TYPES = 'flint'` before invoking `python`. The full study
runner needs no shell-specific environment assignment. Use new result folders;
existing measurements are never overwritten. Repeating the current working
source after later edits measures those edits; the archives preserve this run.

To inspect a saved function profile interactively:

```bash
python -m pstats benchmarks/diagnostics/optimization_2026-11-29_native/after_flint/quartic_n5_k0-rounded/solver.prof
```

At the prompt, enter `sort cumulative`, then `stats 25`, then `quit`.

To regenerate this study's overview, bottleneck, and iteration figures from
saved data (without rerunning the optimizer):

```bash
python benchmarks/diagnostics/optimization_2026-11-29_native/summarize.py
```
