# Initial validation and comparison results

Experiments ran on Windows 11 with Python 3.13.12, SymPy 1.14.0, gmpy2 2.3.2,
CVXPY 1.9.3, Clarabel 0.11.1 and SCS 3.3.1. Standard SDPA was the user's
Windows 7.3.9 executable from `sdpam-7.3.9-windows.zip`.

These are small constructed tests. They demonstrate particular accuracy and
conditioning failures, not superiority on all SDPs. The floating solvers are much
faster on the easy cases at ordinary accuracy. **No SDPA-GMP speedup has been
demonstrated: there is no runnable SDPA-GMP executable here.** The downloaded
`sdpa-gmp-7.1.3.src.20150320.tar.gz` and its extracted directory contain source.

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

Macaulay2 itself, CSDP, and MOSEK have **not** been run on these polynomials. An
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

Peak RSS for Python workers includes interpreter/library imports. Native SDPA and
SDPA-GMP child peak RSS are not measured; null entries must not be interpreted as
zero memory. SDPA-GMP is explicitly skipped rather than assigned invented times.
Both floating comparisons and the proposed SDPA-GMP adapter must be assessed at
matched, *achieved* accuracy before making performance claims.
