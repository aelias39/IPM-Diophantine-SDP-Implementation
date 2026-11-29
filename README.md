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

Only SymPy is a runtime requirement. GMP (`gmpy2`) accelerates rational scalar
arithmetic. The optional FLINT backend also runs dense exact matrix operations
in compiled code; see the backend commands below. `pytest`, CVXPY, NumPy,
Clarabel and SCS are testing/comparison dependencies. Matplotlib generates the
benchmark figures, and psutil monitors isolated benchmark processes.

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
The November 29 optimization checks passed **265 tests** with each of the GMP
and FLINT backends, with one Linux-specific timeout test skipped on Windows.
A subsequently added comparison-policy test and two chart-attribution tests
also passed; the current suite has 269 collected cases. The pure-Python backend passed 168 selected mathematical,
matrix-kernel, and profiling tests. See the saved logs in the
[native optimization study](benchmarks/diagnostics/optimization_2026-11-29_native/README.md).

### Optional compiled exact matrix backend

In the activated environment, install FLINT once:

```bash
python -m pip install -e ".[flint]"
```

With FLINT installed, SymPy normally selects it automatically. To select a
backend explicitly for a fresh process in Git Bash:

```bash
SYMPY_GROUND_TYPES=flint python example.py --case sqrt2 --digits 50
SYMPY_GROUND_TYPES=gmpy python example.py --case sqrt2 --digits 50
SYMPY_GROUND_TYPES=flint python -m pytest -q
```

In PowerShell, set the variable before running Python:

```powershell
$env:SYMPY_GROUND_TYPES = 'flint'
python example.py --case sqrt2 --digits 50
```

Check the selected backend with
`python -c "from sympy.external.gmpy import GROUND_TYPES; print(GROUND_TYPES)"`.
Set the variable before importing SymPy. FLINT still uses exact rationals; it
does not replace the algorithm with a floating-point method. Backend performance
depends on the problem. The measured study used SymPy 1.14.0 and python-flint
0.9.0 in an isolated test directory; it did not alter the existing environment.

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
  certify it. Optional `r,R` record **caller-supplied affine-ball assumptions**;
  the constructor checks `0 < r < R`, not the ball containments. In particular,
  an affine inner radius `r` need not be a lower eigenvalue bound for `X0`.
  The separate optional `rho` is a spectral bound: the constructor verifies
  `rho > 0` and `X0-rho*I >= 0` exactly. It can be supplied independently of `r,R`.
  The earlier constructor's `X0-r*I` restriction has been removed; supply `rho=r`
  if that spectral check was intended. Actual phase transitions and rounding use
  local norms directly; none of `r,R,rho` is needed to execute the solver or
  verify a returned certificate.
* No infeasibility/unboundedness detection, facial reduction, sparse/chordal
  exploitation, general algebraic coefficients, or automatic SOS start finder.
  Unsupported inputs can exhaust a budget. Boundary-only SOS representations
  cannot use this full-cone log-determinant barrier without reduction.
* Exact rational input does not imply a rational optimal point. The implementation
  approximates irrational optima by rational feasible points with rigorous bounds.
* The numerical algorithm is certified by exact arithmetic checks, not by a proof
  assistant. The invariant and termination arguments below do not establish a
  complete Turing bit-complexity bound for this implementation. In particular,
  the supporting estimates in arXiv v2 have the issues listed below; its claimed
  complexity guarantee cannot simply be transferred to this engineering variant.

## Reading the paper into code

The complete 16-page v2 paper was reviewed, including its proofs and references.
The supplied 15-page **Corrections and an exact rational implementation of the
de Klerk-Vallentin algorithm** (`de_klerk_vallentin_exact_arithmetic_corrections.pdf`)
was subsequently checked against the source code. "Corrections note" in code
comments refers to that document. Its analysis was based on the README alone;
the [implementation audit](benchmarks/REPORT.md#corrections-note-audit) records
which source paths and regression tests now support its conclusions.

The final pseudocode cannot be copied literally, and some supporting bounds
need mathematical repair rather than just typographical correction:

| Location | Printed issue or implementation choice |
| --- | --- |
| Section 4 vs Algorithm 3 | The auxiliary cost is **+**`pi_L(X0^-1)` because it is `-g(X0)`. The negative sign in Algorithm 3 does not put `X0` on the auxiliary central path at parameter 1. |
| Sections 3-4 vs Algorithm 3 | The auxiliary parameter decreases; the optimization parameter increases. Algorithm 3 prints the opposite update factors. |
| Algorithm 2 | Its single signed loop condition does not implement both phase stopping rules. We explicitly test the barrier decrement for centering and the actual certified gap for optimization. |
| Equations (10), (14) | The printed lower bounds scale in the wrong direction with the objective. We retain the reciprocal norm definition, using `a <= U_C < 2*a` and `eta=1/(12*U_C)`. For the defining choice, the note proves `eta >= 1/(6*W)` with objective range `W`; our rational choice loses at most a factor two. |
| Lemma 5.1, determinant step | `det(S0)>=1` does not follow from the proposed strictly feasible slack. For `C=diag(1/10,-1/10)` and `trace(X)=1`, that slack has determinant `3/100`. We do not use this estimate. |
| Lemma 5.1, affine radius | A relative inner radius need not satisfy `r<=lambda_min(X0)`. The note's fixed-small-coordinate example disproves the stated dual norm bound even with `det(S0)>1`. The API now keeps `r` and a separately verified spectral bound `rho` distinct. |
| Sections 5-6, global rounding constants | The constants that depend on the invalid estimates must be rederived. We enforce the strict local perturbation budget directly instead of using (12)-(17). |
| Theorem 1.1 vs Theorem 7.1 | Absolute and objective-range-relative accuracy appear in different statements. This API promises the independently verified **absolute duality gap** only. |

These are independently inferred corrections, not an author-issued erratum.
They refer specifically to arXiv:1507.03549v2; the published journal version was
not checked in this audit. The implementation follows the mathematical structure
while documenting its differences from Algorithms 2-3.

The code maps to the paper as follows:

* `problem.py`: the trace geometry, exact independent equalities, projection, and a
  rational orthogonal basis of `ker(A)` from Sections 2.1-2.2. Basis vectors have
  Frobenius norm at most one without introducing irrational square roots.
* `solver.py:newton_step`: equations (6)-(7), or the equivalent coordinate Hessian
  when `dim(ker(A)) < rank(A)`. This substantially reduces the linear system in
  small SOS Gram problems. The two systems are compared in tests.
* `solver.py:solve`: the auxiliary central path from Section 4, followed by the
  original objective path from Section 3. Every iteration takes **two Newton
  steps at the same parameter**, checks positivity, rounds, and checks the
  stronger `1/16` post-rounding decrement bound from the corrections note.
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
Here `X` is the **unrounded point after both Newton steps**. The actual squared
local norm must be **strictly less than `1/1024`**; a bound of `1/256` would allow
the paper's larger `1/16` perturbation and is insufficient for the note's stronger
argument. The code records observed matrix bit sizes, not an asserted universal
version of equation (17).

Two Newton steps reduce the decrement from at most `1/4` to `1/9`, then `1/64`.
With rounding error `a<1/32`, Hessian comparison bounds the new decrement by
`(1/64)/(1-a) + a/(1-a)^2 <= 95/1922 < 1/16`. We now check its square against
`1/256`, which is stronger than Algorithm 2's `1/81` squared check. This margin
matters: `1/9` alone would not justify eventual passage through phase I's
`1/12` barrier-decrement threshold (note Sections 7.1 and 8.2).

By default `eta` and `nu` are also rounded toward their previous values on a
rational grid. The relative parameter change stays between `delta/2` and `delta`,
where `delta=1/(8*ceil(sqrt(n)))`. This preserves the short-step centrality bound
while preventing denominator accumulation from repeated multiplication. Disable
with `SolverOptions(compact_parameters=False)` for the literal rational schedule.
This parameter compression is an extension of the paper's pseudocode.
The compressed update explicitly verifies both ends of the relative-change
interval, so it must preserve centrality **and** make progress (note Section 7.3).
For the implemented grid, its spacing is less than `target*delta/4`; rounding
toward the old value therefore leaves relative progress at least
`delta-(1+delta)*delta/4 >= delta/2`, since `0<delta<=1/8`. The literal update
bounds progress above by `delta` in either direction.
For `q=t_new/t`, the decrement after updating is bounded by
`q*lambda + |q-1|*sqrt(n) <= (1+delta)/9 + delta*sqrt(n) <= 1/4`.

At the phase transition the barrier decrement is at most `1/12`; the initial
objective contribution is at most `1/12`, ensuring a total decrement at most
`1/6 < 1/4`. On exit the Newton multipliers produce a dual slack satisfying

```
eta*S = X^-1 - X^-1*N*X^-1,
```

which is positive definite when the decrement is less than one. The independent
certificate checker still verifies the slack explicitly before accepting a result.
The multiplier is `y=z/eta`, with `z` from the Newton solve at the **current**
iterate and parameter. It is mapped back to the original constraints, and the
certificate uses the original cost, including its constant component on the
feasible affine space (note Section 6.2).

### Termination and the replacement global estimate

The corrections note supplies a termination argument for the exact reference
procedure under strict feasibility and boundedness, with unrestricted resources.
If `B>=||X0||_2+R` and `A>=||D_aux||_F`, then after centering and rounding at
parameter `nu`, the barrier decrement is at most `1/16+nu*B*A`. Geometrically
decreasing `nu` eventually makes it at most `1/12`. If `D_aux=0`, the start is
already the analytic center. These bounds support the argument; they are not
required inputs to the executable stopping test.

In phase II, the current duality gap is at most `5*n/(4*eta)` when the decrement
is at most `1/4`. Geometrically increasing `eta` therefore eventually meets any
positive absolute target. Resource limits may interrupt the implementation;
termination does not imply a polynomial bound on all intermediate bit sizes.

For a global central-path estimate, use a **separate** spectral lower bound
`X0>=rho*I`, not the affine inner radius. The note's Section 5.3 proves, for
objective `D` and central parameter `t>0`,

```
||S_D(t)||_F <= (R*||D||_F + n/t)/rho,
||X_D(t)^-1||_2 <= (t*R*||D||_F + n)/rho.
```

Indeed, `rho*trace(S) <= <X0,S> = <D,X0-X_D(t)> + n/t`; positivity bounds
the slack's Frobenius and operator norms by its trace. A rational spectral
bound can be computed as `rho=1/sqrt_upper(<X0^-1,X0^-1>)`. The optimizer keeps
using its directly verified local norm; this replacement estimate is documented
and tested without introducing an unused global-rounding mode.

The counterexamples, scale-sensitive initialization, strict rounding threshold,
Newton contraction, and current-iterate dual certificate are tested in
`tests/test_paper_corrections.py`:

```bash
python -m pytest -q tests/test_paper_corrections.py
```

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
`benchmarks/comparisons/2026-10-12-sos/macaulay2_results.json`. The SDPA backend of this installed M2 version
also produced interface errors and failed an easy control; those results are
retained as diagnostics, not used for a clean SDPA performance ranking.
MOSEK has not been tested. `benchmarks/macaulay2_cases.m2` remains a short example
that can be loaded directly in M2.

## Visual n-variable SOS benchmarks

Browse the [benchmark index](benchmarks/README.md) for dated comparison folders
with figures and raw evidence. Profiling and internal ablations are organized
separately under [diagnostics](benchmarks/diagnostics/README.md).

`benchmarks/nvar_sos.py` compares this exact solver, **SDPA-GMP with rational
projection**, and **Macaulay2's `solveSOS` with CSDP and built-in rational recovery**.
It generates PNG/SVG figures, a CSV table, a JSON report, and raw solver output.
The latest November 29 rerun uses the optimized FLINT backend in WSL:
[balanced n=2..5 chart](benchmarks/comparisons/2026-11-29-native-flint/balanced-k0.png),
[scaled n=2..4 chart](benchmarks/comparisons/2026-11-29-native-flint/scaled-k6.png), and
[35-digit GMP comparison](benchmarks/comparisons/2026-11-29-native-flint/high_accuracy.png).
See [the latest results](benchmarks/comparisons/2026-11-29-native-flint/README.md)
and [the method and complete rerun commands](benchmarks/comparisons/2026-11-29-native-flint/METHODS.md#run-it-again).
The [preceding optimization comparison](benchmarks/comparisons/2026-11-29-post-optimization/README.md)
remains available as a historical run.
The earlier [balanced sweep](benchmarks/comparisons/2026-11-06-nvar/nvar_balanced-k0.png) and
[scaled sweep](benchmarks/comparisons/2026-11-06-nvar/nvar_scaled-k6.png) remain available with their
[historical interpretation](benchmarks/REPORT.md#growing-n-variable-sos-comparisons).
Use WSL to run all three on the same platform. `sosdecTernary` is not the routine
being benchmarked: it is restricted to ternary forms, whereas `solveSOS` accepts
the n-variable Gram problems used here.

From PowerShell in the project directory, enter the existing Linux installation:

```powershell
wsl -d Ubuntu-24.04
```

Then, in the Linux terminal:

```bash
cd "/mnt/c/Users/eleme/OneDrive/Desktop/CS Research Track Program/sdp_research_implementation"
source tmp/venv-wsl/bin/activate
```

The Linux environment is separate from Windows `.venv`. On a fresh checkout,
first create it with `python3 -m venv tmp/venv-wsl`; on this machine it already
exists. Install/update dependencies once after pulling the new benchmark code:

```bash
python -m pip install -e ".[test,benchmark,gmp]"
```

The existing executables are `/usr/bin/M2` and `tmp/sdpa-gmp/sdpa_gmp`. The harness
discovers them automatically here. On another installation, pass `--m2 /path/M2`
and `--sdpa-gmp /path/sdpa_gmp`. Missing executables are explicitly marked skipped.

A small first run:

```bash
python benchmarks/nvar_sos.py --variables 2 3 --digits 4 --repeats 1 --timeout 60 --output benchmarks/scratch/my_nvar_smoke.json
```

A repeated variable-count sweep, with a 120-second **per-trial** wall limit:

```bash
python benchmarks/nvar_sos.py --variables 2 3 4 5 --digits 6 --repeats 3 --timeout 120 --output benchmarks/scratch/my_nvar_run.json
```

Vary coefficient scaling separately, or request higher accuracy:

```bash
python benchmarks/nvar_sos.py --variables 2 3 4 --scale-exponents 0 3 6 --digits 6 --repeats 3 --timeout 120 --output benchmarks/scratch/my_nvar_scaling.json
python benchmarks/nvar_sos.py --variables 2 3 --digits 20 --repeats 3 --timeout 120 --output benchmarks/scratch/my_nvar_accuracy.json
```

The figures are `benchmarks/scratch/my_nvar_run-k0.png` and `.svg`; open them directly in
VS Code or Windows Explorer. Each coefficient scale gets its own figure. Reports
are saved after every trial. Existing output JSON files are never overwritten:
choose a new output name for a new experiment. Regenerate figures or independently
recheck saved successful certificates without solving again:

```bash
python benchmarks/nvar_sos.py --plot-only benchmarks/scratch/my_nvar_run.json
python benchmarks/nvar_sos.py --check benchmarks/scratch/my_nvar_run.json
python -m pytest tests/test_nvar_benchmark.py -q
```

Windows-only users can activate `.venv` as above and run the same Python commands
with `--solvers exact`; plotting and certificate checking also work on Windows.
For comparable timings, run all backends inside the same WSL environment.

### What this benchmark measures

The family is `f=(sum_i a_i*x_i^2)^2`, where
`a_i=10^floor(k*i/(n-1))`. All cases are quartic; `--variables` increases the
number of polynomial variables and `--scale-exponents` changes the coefficient
range. The full degree-two monomial vector has `N=n*(n+1)/2` entries, giving a
PSD matrix of size `N x N` and `binomial(n+3,4)` coefficient equalities. All three
backends use the same monomial order and minimize `trace(Q)`.

The optimum is provably `sum_i a_i^2`: the coefficients of `x_i^4` fix those
diagonal entries, all other diagonals are nonnegative, and the rank-one Gram
matrix of `sum_i a_i*x_i^2` attains the bound. The exact solver receives a
different, positive definite diagonal Gram matrix with strictly larger trace.
This is a **structured optimization/scaling control**, not an attempt to discover
whether these obviously SOS polynomials are SOS, nor an Artin multiplier search.

Success requires exact polynomial identity, exact PSD, and an absolute trace gap
at most `10^(-digits)`, independently checked over the original rational data.
The plots distinguish a feasible SOS certificate from an accurate optimum.
The known optimum is used only for auditing, never for reconstruction or solving.
GMP receives an exact projection onto the coefficient equalities. M2 uses its
own rational reconstruction. A failure is specific to those workflows/settings.

Time includes a fresh Python process, imports, instance construction, native
solver startup, solving, reconstruction, audit and candidate export for every
backend. The exact backend still has the advantage of a supplied feasible start.
Memory is the maximum **sampled sum of process-tree RSS**, including interpreters
and descendants, at roughly 50 ms intervals. Shared pages may count more than
once, and short spikes may be missed. It is not an algorithmic space bound.

Circles show successful-run median times, with min/max bars; crosses show time
spent on unsuccessful attempts. Timeouts and failed audits are never plotted as
successful solves. The matrix-size panel and verification counts help interpret
gaps in the runtime curves. The solver order rotates between repetitions.

`--digits` specifies the common absolute **audit** target. It does not change
CSDP's default numerical tolerances. GMP defaults to internal tolerance digits
`digits + 2*k + 12` to account for objective scaling; override with
`--sdpa-settings-digits`. `--sdpa-lambda` controls GMP initialization and
`--round-tol` controls M2's rational recovery. Retain unsuccessful default runs
when experimenting with improved settings, and do not treat them as impossibility
results. Increasing `n` enlarges the SDP for every backend.

## Profiling and auditing rounding

Use the existing activated virtual environment. Python includes `cProfile` and
`pstats`; no profiling package needs to be installed from PyPI. The additional
plots use Matplotlib from the existing `benchmark` extra.

Start with a small complete solve:

```bash
python benchmarks/profile_solver.py --cases sqrt2 --digits 6 --output benchmarks/scratch/my_profile
```

This runs three **separate** passes over the current optimizer, without altering its calculations:

1. **Baseline:** normal solve timing, with a lightweight iteration counter.
2. **Profile:** `cProfile` call counts, self times, and cumulative times.
3. **Audit:** additional exact checks of Newton equations, every scalar
   Diophantine approximation, and every before/after rounding pair.

All successful passes export and reload an exact primal-dual certificate. The
audit checks the original equalities, positive definiteness, local perturbation
bound, pre/post centrality, and known analytical optimum. It also checks
intermediate primal-dual pairs during optimization. These checks provide evidence
for the tested trajectories; profiling and tests are not a proof for all SDPs.

For more representative cases, use:

```bash
python benchmarks/profile_solver.py --cases sqrt2 offcenter_trace dense_0 rotated_sos_6 quartic_n3_k0 --digits 6 --repeats 2 --max-seconds 300 --output benchmarks/scratch/my_profile_suite
```

The noncentral start exercises phase I; `dense_0` uses the constraint Newton
system; the other cases also exercise the nullspace system. Compare rounding
against the same implementation without it under the same entry-bit guard:

```bash
python benchmarks/profile_solver.py --cases sqrt2 rotated_sos_6 --digits 6 --no-rounding --max-entry-bits 20000 --output benchmarks/scratch/my_unrounded_profile
```

An unrounded run may hit its bit guard after very few iterations. This is a
recorded resource limit, not an optimality certificate. Parameter compression
stays enabled in both variants. Limits are cooperative between exact operations,
not hard operating-system time or memory quotas.

Each case directory contains:

- `summary.json`: settings, versions, source hashes, wall and process CPU timings, certificate status,
  actual change counts, and agreement between successful passes.
- `solver.prof`, `profile.txt`, `functions.csv`: the profile and readable tables.
- `iterations.csv` and `iterations.jsonl`: per-iteration entry changes, matrix
  and largest-entry bit sizes, exact perturbation scalars, objective changes,
  centrality, and known-optimum error. Floating values are display-only.
- `matrices.json`: exact before/after matrices at iterations 1, 2, 10 and the last
  completed iteration. Very large scalars use hexadecimal numerator/denominator
  text, readable with `benchmarks.profile_solver.decode_exact`.
- `rounding.png` / `rounding.svg`: bit sizes, perturbations, objective accuracy,
  and the profile's time breakdown. Use `--no-plots` to skip plotting.
- `certificate-*.json`: independently rechecked successful outputs.

The script refuses to overwrite an existing case summary; choose a new output
directory for a new experiment. To inspect the saved profile interactively:

```bash
python -m pstats benchmarks/scratch/my_profile/sqrt2-rounded/solver.prof
```

At its prompt, enter `sort cumulative`, `stats 25`, then `quit`. Cumulative times
include callees: continued-fraction time is **inside** rounding time, and matrix
inversions appear inside several stages. Do not add overlapping cumulative times.
Profile and audit runs include instrumentation overhead and are not normal solve
timings. Baseline times exclude imports, problem construction, plotting, and the
extra final recheck; they are not directly comparable with the n-variable
benchmark's end-to-end process timings. Matrix bit counts are storage proxies,
not peak RAM. Local rounding error is not distance to the optimal matrix.
The per-iteration audit timing fields also include observer overhead; use the
separate cProfile pass to locate production costs.

Run the diagnostic regression tests with:

```bash
python -m pytest tests/test_profiling.py -q
```

See [the profiling findings](benchmarks/PROFILING.md) for measured results and
priorities for further optimization.

The November 26 optimization keeps intermediate matrix arithmetic in QQ, builds
Hessian traces directly, caches fixed matrix maps, and reduces indexing in exact
PSD and bit-size checks. The rounding and certificate conditions are unchanged.
Run the full correctness suite (including 50- and 100-digit tests) with:

```bash
python -m pytest -q
```

For a shorter run, use `python -m pytest -q -m "not slow"`. To compare two saved
profiling runs with the same cases, settings, and environment:

```bash
python benchmarks/compare_profiles.py --before benchmarks/scratch/my_before --after benchmarks/scratch/my_after --output benchmarks/scratch/my_comparison
```

This writes a JSON table, Markdown table, and PNG/SVG chart. It rejects failed
or uncertified passes and requires identical exact solutions, iteration counts,
gaps, and observed bit statistics. Only unprofiled runs enter the timing medians.
See [the optimization section](benchmarks/PROFILING.md#november-26-optimizing-equivalent-exact-arithmetic)
for the measurements and commands to reproduce the original-version comparison.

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
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/macaulay2.py --backends CSDP --families rotated --exponents 6 --output benchmarks/scratch/demo_m2.json
Get-Content benchmarks/scratch/demo_m2-raw/csdp-rotated_sos_6/stdout.txt
# Solve the identical rational trace problem and check its saved certificate.
python example.py --case rotated_sos_6 --digits 12 --certificate benchmarks/scratch/demo-exact.json
python -c "from sdp_ipm.serialization import check_certificate_file; c=check_certificate_file('benchmarks/scratch/demo-exact.json'); assert c.valid; print('Exact certificate verified; gap =', c.gap.evalf(8))"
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
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/macaulay2.py --backends CSDP --families rotated --exponents 6 --normalize --feasibility-only --round-tol 20 --output benchmarks/scratch/demo_m2_normalized.json
# All 56 objective / normalization / reconstruction / variable-change controls:
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/research_controls.py
# Complete rounded solves versus the same solver without iterate rounding:
python benchmarks/ablation.py --complete --cases sqrt2 rotated_sos_6 --digits 12 --output benchmarks/diagnostics/my_run/rounding_completion_windows.json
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
python benchmarks/macaulay2.py --backends CSDP --families rotated --exponents 6 --output benchmarks/scratch/demo_m2.json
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
wsl -d Ubuntu-24.04 -- tmp/venv-wsl/bin/python benchmarks/run.py --digits 35 --repeats 3 --sdpa-settings-digits 65 --sdpa-lambda 1e25 --solvers exact SDPA-GMP --sdpa-gmp tmp/sdpa-gmp/sdpa_gmp --cases sqrt2 sos_12 rotated_sos_6 --output benchmarks/comparisons/my_run/gmp_comparison.json
```

`--digits` is the absolute audit target. `--sdpa-settings-digits` is SDPA's
internal relative stopping tolerance; large objective magnitudes require tighter
settings to attain an absolute target. `--sdpa-lambda` controls its initial scale.
Default settings failed some large cases; the tuned settings above succeeded.
The retained paired comparison uses the successful tuned settings. Superseded
pilots were removed; a default-setting failure is not evidence of a fundamental
limitation of arbitrary precision.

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
These results are in `benchmarks/comparisons/2026-10-09-floating-point/sdpa_results.json`; they are not SDPA-GMP results.
To reproduce with an available standard SDPA executable:

```bash
python benchmarks/run.py --digits 6 --solvers SDPA --sdpa C:/path/sdpa.exe --cases sqrt2 sos_0 sos_6 sos_12 sos_20
```

Exact benchmark runs also export full rational data and primal-dual certificates.
These can be rechecked independently of the optimizer:

```python
from sdp_ipm.serialization import check_certificate_file
assert check_certificate_file("benchmarks/comparisons/2026-10-09-floating-point/exact-sos_20-0/certificate.json").valid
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
