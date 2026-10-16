# Exact rational SDP research solver

A readable SymPy implementation of a two-phase short-step interior-point method
with continued-fraction rounding, based on de Klerk and Vallentin,
[*On the Turing model complexity of interior point methods for semidefinite
programming*, arXiv:1507.03549v2](https://arxiv.org/abs/1507.03549v2).

It solves

```
minimize    trace(C X)
subject to  trace(A[i] X) = b[i],  X >= 0,
```

using rational arithmetic throughout optimization and certificate verification.
Each successful result includes exact primal and dual feasible points with
`0 <= primal_objective - dual_objective <= tolerance`. **Tolerance is an absolute
objective gap**, not entrywise accuracy, relative error, or a displayed digit count.

This is a small dense research implementation, not a production replacement for
SDPA-GMP, CSDP, or MOSEK. The paper proposes possible practical improvements; it
does not establish a speed advantage over those solvers. Tests and benchmarks in
this repository do not prove correctness on every SDP or a general speedup.

## Install and run on Windows

Use **Git Bash** for the examples below, or activate the environment in
PowerShell or Command Prompt using the commands in the table. Run commands from
the project directory with Python 3.11 or newer installed.

### One-time setup

Create the environment, activate it, and install the project and dependencies:

```bash
python -m venv .venv
source .venv/Scripts/activate
python -m pip install -e ".[test,benchmark,gmp]"
```

For PowerShell or Command Prompt, replace the `source` line with the appropriate
activation command below. The creation and installation commands are the same.
On this machine, `.venv` is already set up; skip directly to everyday use.

Only SymPy is a runtime requirement. GMP (`gmpy2`) is strongly recommended for
speed; SymPy automatically selects it when available. `pytest`, CVXPY, NumPy,
Clarabel and SCS are testing/comparison dependencies.

### Everyday use

In each new terminal session, enter the project directory and activate the
existing environment with **one** command for your shell:

| Shell | Activation command |
| --- | --- |
| Git Bash (recommended) | `source .venv/Scripts/activate` |
| PowerShell | `.\.venv\Scripts\Activate.ps1` |
| Command Prompt (`cmd.exe`) | `.venv\Scripts\activate.bat` |

If PowerShell reports that running scripts is disabled, use Git Bash or Command
Prompt instead, or allow local scripts for the current PowerShell session:

```powershell
Set-ExecutionPolicy -Scope Process -ExecutionPolicy RemoteSigned
.\.venv\Scripts\Activate.ps1
```

The process-scoped policy change ends when that PowerShell session closes.

Activation makes `python` use this environment in the current shell. Installed
dependencies persist between sessions; you do **not** recreate the environment
or reinstall packages each time. Rerun the installation command when dependencies
or project packaging settings change, or when setting up a new environment.
The editable install (`-e`) picks up changes to the Python source without
reinstallation. See the [Python venv documentation](https://docs.python.org/3/library/venv.html#how-venvs-work)
for how activation selects the interpreter.

After activation, these commands work in all three shells:

```bash
python example.py --case sqrt2 --digits 50
python -m pytest -q
```

Run `deactivate` when finished. The remaining Windows Python examples assume
`.venv` is activated. Examples that require PowerShell are labelled explicitly.

The full tests include 50- and 100-digit absolute gap targets. For a shorter run:

```bash
python -m pytest -m "not slow" -q
```

The full suite can take several minutes. Use `-v` to see the current test or
`--durations=10` to list the slowest tests when it finishes.
The latest full Windows run passed **138 tests**, with one Linux-specific timeout
test skipped; that test also passed under WSL.

To exercise the SOS cases and save a result for independent checking:

```bash
python -m pytest -q tests/test_sos.py
python example.py --case rotated_sos_6 --digits 20 --certificate tmp/my-certificate.json
python -c "from sdp_ipm.serialization import check_certificate_file; assert check_certificate_file('tmp/my-certificate.json').valid; print('Certificate verified')"
```

The certificate checker verifies exact equalities, positive semidefiniteness of
both primal and dual matrices, and the requested absolute gap. A passing test
suite is evidence across those tested cases, not a proof that every SDP is
supported. In particular, the feasible problem `trace(X)=1, X11=0, X>=0` has only
singular feasible matrices; this solver rejects it because no positive definite
`X0` exists. It also does not classify infeasible or unbounded problems.

## Python API

```python
from sympy import Matrix, diag
from sdp_ipm import SDPProblem, solve, verify_certificate

# X11=1, X22=2, minimize 2*X12; optimum = -2*sqrt(2).
problem = SDPProblem(
    C=Matrix([[0, 1], [1, 0]]),
    A=[diag(1, 0), diag(0, 1)],
    b=[1, 2],
    X0=diag(1, 2),
)
result = solve(problem, tolerance="1e-50")
assert verify_certificate(problem, result.X, result.y, "1e-50").valid
print(result.objective.evalf(55))  # display only
print(result.gap.evalf())
```

Pass integers, SymPy `Rational`, `Fraction`, finite `Decimal`, or decimal/fraction
strings. Binary floats, symbols, and irrational data are rejected. Use `"0.1"` or
`Rational(1,10)`, rather than a Python float. Explicit `Rational(float_value)` is
possible but then describes the binary value, not the intended decimal.

Matrices and result data are immutable. Redundant equalities are removed exactly
for linear solves; all original equalities are verified and dual multipliers are
mapped back to the original order. Off-diagonal trace terms are counted twice.

`SolverOptions` provides iteration, time, and entry-bit limits, optional history,
and switches for iterate rounding and parameter compression. Limits raise
`IterationLimit` or `ResourceLimit`, never a false optimal status. Checks are
cooperative between exact operations: they are not an OS memory limit or an
interruptible linear-algebra timeout. A callback receives immutable
`(IterationInfo, X)` after each completed iteration. History is off by default to
avoid keeping all past rational iterates/statistics alive.

## Assumptions and limitations

* Supply **a rational strictly feasible starting matrix** `X0`: `A(X0)=b` exactly
  and `X0` positive definite. Finding one is a separate problem. The first phase
  centers an already feasible point; it does not find feasibility.
* The paper assumes a bounded feasible region and known inner/outer radii.
  This implementation requires boundedness for general convergence but does not
  certify it. Optional `r,R` record those assumptions. `R` is caller supplied;
  it is not globally verified. The optional `r` check conservatively requires
  `X0-r*I >= 0`, stronger than an inner ball restricted to the affine space.
  Actual phase transitions are tested directly, so neither radius is needed to
  execute the implementation or verify a returned certificate.
* No infeasibility/unboundedness detection, facial reduction, sparse/chordal
  exploitation, general algebraic coefficients, or automatic SOS start finder.
  Unsupported inputs can exhaust a budget. Boundary-only SOS representations
  cannot use this full-cone log-determinant barrier without reduction.
* Exact rational input does not imply a rational optimal point. The implementation
  approximates irrational optima by rational feasible points with rigorous bounds.
* The numerical algorithm is certified by exact arithmetic checks, not by a proof
  assistant. The polynomial-time theorem belongs to the paper under its stated
  hypotheses; this engineering variant has not received a complete independent
  bit-complexity proof or large-scale performance evaluation.

## Reading the paper into code

The complete 16-page v2 paper was reviewed, including its proofs and references.
The final pseudocode cannot be copied literally:

| Location | Printed issue or implementation choice |
| --- | --- |
| Section 4 vs Algorithm 3 | The auxiliary cost is **+**`pi_L(X0^-1)` because it is `-g(X0)`. The negative sign in Algorithm 3 does not put `X0` on the auxiliary central path at parameter 1. |
| Sections 3-4 vs Algorithm 3 | The auxiliary parameter decreases; the optimization parameter increases. Algorithm 3 prints the opposite update factors. |
| Algorithm 2 | Its single signed loop condition does not implement both phase stopping rules. We explicitly test the barrier decrement for centering and the actual certified gap for optimization. |
| Equation (10) | We use the defining reciprocal Hessian norm, with an exact rational upper bound for its square root. The printed subsequent lower bound is not used; its scaling with the objective is inconsistent with that reciprocal. |
| Sections 5-6 | The global rounding constants require careful additional normalizations (including `det(S0)>=1` and relating `r` to the smallest eigenvalue). We instead enforce the local perturbation budget directly. |
| Theorem 1.1 vs Theorem 7.1 | Absolute and objective-range-relative accuracy appear in different statements. This API promises the independently verified **absolute duality gap** only. |

These are corrections inferred from the paper's derivation, not an author-issued
erratum. The implementation follows the mathematical structure while documenting
its differences from Algorithms 2-3.

The code maps to the paper as follows:

* `problem.py`: the trace geometry, exact independent equalities, projection, and a
  rational orthogonal basis of `ker(A)` from Sections 2.1-2.2. Basis vectors have
  Frobenius norm at most one without introducing irrational square roots.
* `solver.py:newton_step`: equations (6)-(7), or the equivalent coordinate Hessian
  when `dim(ker(A)) < rank(A)`. This substantially reduces the linear system in
  small SOS Gram problems. The two systems are compared in tests.
* `solver.py:solve`: the auxiliary central path from Section 4, followed by the
  original objective path from Section 3. Every iteration takes **two Newton
  steps**, checks positivity, rounds, and checks the `1/9` decrement condition.
* `exact.py:diophantine`: continued-fraction convergents satisfying Theorem 2.1's
  strict error and denominator bounds, tested against exact inequalities.
* `solver.py:round_iterate`: rounds coordinates in `ker(A)`, then reconstructs
  from `X0`. Rounding individual matrix entries would lose exact feasibility.
* `certificate.py`: independently checks `X>=0`, `A(X)=b`, `S=C-A*(y)>=0`, and
  `0 <= <C,X>-b'y <= tolerance`, using exact Schur complements even for singular
  PSD matrices. Weak duality then proves the returned objective bound.

For the local rounding rule let `d=dim(ker(A))`, `u>=||X^-1||_F` and
`s>=sqrt(d)`, both rational. Each coordinate error is less than
`1/(32*u*s)`, so `||Delta X||_X < 1/32 < 1/16`, the Section 6 allowance.
The actual squared local norm is checked as well. This avoids floating eigenvalue
estimates and overly conservative global constants. The code records observed
matrix bit sizes, not an asserted universal version of equation (17).

By default `eta` and `nu` are also rounded toward their previous values on a
rational grid. The relative parameter change stays between `delta/2` and `delta`,
where `delta=1/(8*ceil(sqrt(n)))`. This preserves the short-step centrality bound
while preventing denominator accumulation from repeated multiplication. Disable
with `SolverOptions(compact_parameters=False)` for the literal rational schedule.
This parameter compression is an extension of the paper's pseudocode.

At the phase transition the barrier decrement is at most `1/12`; the initial
objective contribution is at most `1/12`, ensuring a total decrement at most
`1/6 < 1/4`. On exit the Newton multipliers produce a dual slack satisfying

```
eta*S = X^-1 - X^-1*N*X^-1,
```

which is positive definite when the decrement is less than one. The independent
certificate checker still verifies the slack explicitly before accepting a result.

## Sum-of-squares application

```python
from sympy import expand
from sdp_ipm import solve
from sdp_ipm.sos import large_coefficient_case, gram_polynomial, weighted_squares

case = large_coefficient_case(20)  # M = 10**20
result = solve(case.problem, "1e-20")
assert gram_polynomial(result.X, case.monomials) == case.polynomial
terms = weighted_squares(result.X, case.monomials)
assert all(weight > 0 for weight, poly in terms)
assert expand(sum(weight*poly**2 for weight, poly in terms)) == case.polynomial
```

`gram_problem(f, variables, monomials, X0)` also builds coefficient-matching
constraints for custom polynomials over QQ, including coefficients that must be
zero. `weighted_squares` produces positive rational weights and rational
polynomials, avoiding algebraic square roots. This is an exact nonnegativity
certificate. It is not a general SOS decision procedure.

The reproducible stress family is

```
f_M(x,y) = (M*x^2-y^2)^2 + (x*y)^2
         = M^2*x^4 + (1-2*M)*x^2*y^2 + y^4,
M = 10^k, k in {0, 6, 12, 20}.
```

In the monomial basis `(x^2,xy,y^2)`, all feasible Gram matrices are

```
Q(t) = [[M^2, 0, t], [0, 1-2*M-2*t, 0], [t, 0, 1]],
-M <= t <= -M+1/2.
```

We supply the strict start `t=-M+1/4` and **minimize trace(Q)**. The known optimum
is `M^2+1` at `t=-M+1/2`. Thus the test performs optimization rather than returning
the supplied feasibility witness. The feasible region is bounded. The large
scale disparity stresses numerical solvers; for `M=10^20`, binary64 also loses
the `+1` in the middle polynomial coefficient. These are constructed stress tests,
not a representative application corpus. Rescaling/basis selection can greatly
help numerical solvers, so failures are specific to the recorded formulation.

The [Macaulay2 solver documentation](https://macaulay2.com/doc/Macaulay2-1.24.05/share/doc/Macaulay2/SemidefiniteProgramming/html/___Solver.html)
lists CSDP, SDPA, MOSEK and its own M2 solver, with CSDP the default. The
[coefficient-field documentation](https://macaulay2.com/doc/Macaulay2/share/doc/Macaulay2/SumsOfSquares/html/_coefficient_spfield.html)
explains numerical solving followed by attempted rational reconstruction; it does
not guarantee reconstruction succeeds. Do not assume that every backend and
variant has identical precision support.

Actual WSL runs now use **Macaulay2 1.22 / CSDP 6.2.0**. All four original
polynomials above produce valid exact rational SOS decompositions through that
workflow. Its reconstruction matters: direct numerical solver failures do not
establish failures of Macaulay2. For `sos_20`, its returned decomposition is valid,
but the trace is `1/5` above the optimum.

The harder family `rotated_large_coefficient_case(k)` substitutes `u=x+y, v=x-y`:

```
g_M(x,y) = (M*(x+y)^2-(x-y)^2)^2 + ((x+y)*(x-y))^2.
```

In the same standard basis, Macaulay2/CSDP returns no SOS for `k=6,12,20`, reporting
dual infeasibility in its convention. The supplied strict Gram witnesses prove
feasibility, so those numerical statuses are not exact infeasibility certificates.
This solver has independently certified `k=6,12` at absolute gap `1e-20`.
Changing variables back helps CSDP, so this is a **formulation-dependent** failure,
not a claim that all floating-point approaches necessarily fail.

`benchmarks/macaulay2.py` runs fresh M2 processes and independently checks the
rational Gram matrices in Python. Its transcripts and outcomes are saved in
`benchmarks/macaulay2_results.json`. The SDPA backend of this installed M2 version
also produced interface errors and failed an easy control; those results are
retained as diagnostics, not used for a clean SDPA performance ranking.
MOSEK has not been tested. `benchmarks/macaulay2_cases.m2` remains a short example
that can be loaded directly in M2.

## Reproducible comparisons

### A short demonstration on this Windows machine

No reboot or switch of operating systems is needed: `wsl ...` runs Linux commands
from PowerShell. Ubuntu-24.04, Macaulay2, and the local GMP build are already set up
on this machine. For this demonstration, open **PowerShell**, enter the repository,
and activate the Windows environment:

```powershell
Set-Location "C:\Users\eleme\OneDrive\Desktop\CS Research Track Program\sdp_research_implementation"
.\.venv\Scripts\Activate.ps1
# Trace optimization: the tested M2/CSDP workflow reports dual infeasibility.
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/macaulay2.py --backends CSDP --families rotated --exponents 6 --output benchmarks/demo_m2.json
Get-Content benchmarks/demo_m2-raw/csdp-rotated_sos_6/stdout.txt
# Solve the identical rational trace problem and check its saved certificate.
python example.py --case rotated_sos_6 --digits 12 --certificate benchmarks/demo-exact.json
python -c "from sdp_ipm.serialization import check_certificate_file; c=check_certificate_file('benchmarks/demo-exact.json'); assert c.valid; print('Exact certificate verified; gap =', c.gap.evalf(8))"
```

Expected evidence is `SDP solved, dual infeasible` / `NO_GRAM` from the recorded
Macaulay2 1.22 / CSDP 6.2.0 configuration, versus a verified absolute primal-dual
gap at most `1e-12` from this implementation. This is a version-and-settings-specific
comparison, not a claim that Macaulay2 can never solve the polynomial. The exact
solver is given a strict feasible start, whose trace is **2 above the optimum**;
the near-optimality certificate is the additional result of optimization.

Check the stronger control as well: a feasibility-only call after dividing by
`M^2`. In the recorded run, CSDP reports numerical feasibility but Macaulay2 prints
`rounding failed, returning real solution`; it does not obtain an exact SOS.

```powershell
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/macaulay2.py --backends CSDP --families rotated --exponents 6 --normalize --feasibility-only --round-tol 20 --output benchmarks/demo_m2_normalized.json
# All 56 objective / normalization / reconstruction / variable-change controls:
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/research_controls.py
# Complete rounded solves versus the same solver without iterate rounding:
python benchmarks/ablation.py --complete --cases sqrt2 rotated_sos_6 --digits 12 --output benchmarks/rounding_completion_windows.json
```

The controls include successful M2 runs and are analyzed in
[`benchmarks/REPORT.md`](benchmarks/REPORT.md). A feasibility-only call is assessed
for an exact SOS identity, not for trace optimality. Normalized results are scaled
back before checking the original rational polynomial.

If you prefer an interactive Linux terminal, enter `wsl -d Ubuntu-24.04` in
PowerShell, then run:

```bash
cd '/mnt/c/Users/eleme/OneDrive/Desktop/CS Research Track Program/sdp_research_implementation'
source tmp/venv-wsl/bin/activate
python benchmarks/macaulay2.py --backends CSDP --families rotated --exponents 6 --output benchmarks/demo_m2.json
exit
```

`exit` returns to PowerShell. The Linux environment `tmp/venv-wsl` is separate
from the Windows `.venv`; activating one does not activate the other. The
one-shot `wsl ...` commands in this README select the Linux environment's Python
explicitly because they do not enter an activated interactive Linux shell.

### Full benchmarks

With the Windows `.venv` activated:

```bash
python benchmarks/run.py --digits 35 --repeats 3
python benchmarks/ablation.py
```

Macaulay2 and a compiled SDPA-GMP executable are now available in the existing
**Ubuntu-24.04 WSL** distribution. From PowerShell in this repository:

```powershell
# Run Macaulay2's full SOS workflow, including rational reconstruction:
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/macaulay2.py
# Same-platform, repeated exact-vs-GMP benchmark with tuned numerical settings:
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/run.py --digits 35 --repeats 3 --sdpa-settings-digits 65 --sdpa-lambda 1e25 --solvers exact SDPA-GMP --sdpa-gmp tmp/sdpa-gmp/sdpa_gmp --cases sqrt2 sos_12 rotated_sos_6 --output benchmarks/gmp_comparison.json
```

`--digits` is the absolute audit target. `--sdpa-settings-digits` is SDPA's
internal relative stopping tolerance; large objective magnitudes require tighter
settings to attain an absolute target. `--sdpa-lambda` controls its initial scale.
Default settings failed some large cases; the tuned settings above succeeded.
The benchmark retains both experiments rather than counting a default-setting
failure as a fundamental limitation of arbitrary precision.

The harness runs fresh processes, records versions and settings, and evaluates
returned matrices against the **original rational data**, not float-converted
coefficients. It checks exact feasibility separately from numerical accuracy.
Reports contain objective error against analytical optima, equality residual,
duality gap, optional polynomial-identity checks, timings and peak process working
set. A numerical `optimal` status alone is not accepted as evidence of accuracy.
The actual target is passed to each floating-point solver; failures below its
precision floor are retained. Use `--digits 6` for an ordinary-accuracy control.

The checked-in JSON reports and `benchmarks/REPORT.md` state what was actually
run. Peak process memory includes imports/interpreter; observed rational bit size
is a different measure and is not peak RSS. New Linux runs measure native SDPA-GMP
RSS using GNU time and report the Python wrapper separately; older reports have
no native measurement. Exact solves have a supplied feasible start whereas comparison
backends initialize themselves, so timings do not isolate algorithmic differences.

Standard **SDPA 7.3.9 for Windows** was found in the user's separate
`sdpam-7.3.9-windows.zip` archive and tested, including ordinary-accuracy controls.
These results are in `benchmarks/sdpa_results.json`; they are not SDPA-GMP results.
To reproduce with an available standard SDPA executable:

```bash
python benchmarks/run.py --digits 6 --solvers SDPA --sdpa C:/path/sdpa.exe --cases sqrt2 sos_0 sos_6 sos_12 sos_20
```

Exact benchmark runs also export full rational data and primal-dual certificates.
These can be rechecked independently of the optimizer:

```python
from sdp_ipm.serialization import check_certificate_file
assert check_certificate_file("benchmarks/exact-sos_20-0/certificate.json").valid
```

The SDPA adapter clears denominators to export integer data **without decimal
input loss**, reverses SDPA's primal/dual sign convention, sets arithmetic/output
precision, and audits the returned decimal matrices as rationals. Its parser and
sign/scaling mapping are unit-tested and have now been exercised against the
compiled 2015 SDPA-GMP release. GMP also gets a timed rational projection onto the
original equalities, followed by the same exact certificate checker; successful
projected certificates are exported separately. This makes the comparison more
useful than demanding that a printed numerical matrix satisfy equalities exactly
without any reconstruction.

`sdpa-gmp-7.1.3.src.20150320.tar.gz` contains source, not a Windows executable or
Macaulay2. `benchmarks/build_sdpa_gmp.sh` builds that archive under WSL using C++11.
It changes only the hard-coded **output format** from 12 to 200 decimal places;
the optimization algorithm is unchanged. Modern upstream versions support
configurable output formatting. The build script installs no system packages.
The setup performed for this comparison installed Macaulay2, CSDP, standard SDPA,
and Python environment tools into Ubuntu using apt. The isolated Python environment
and compiled executable are under this repository's ignored `tmp/` directory.

The rounding ablation isolates bit growth in this implementation; **it is not an
SDPA-GMP performance result**. Establishing a speed/memory advantage over SDPA-GMP
requires matched accuracy, measured residuals, repeated isolated runs, and a larger
problem corpus. The measured small-case timings favor **SDPA-GMP**, not this
Python implementation. See `benchmarks/REPORT.md` for measured times and limits.
