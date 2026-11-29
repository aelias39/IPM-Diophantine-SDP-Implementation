# External comparisons after native arithmetic optimization

This rerun measures the solver from commit
`90efb16` with the FLINT exact rational matrix backend against the installed
SDPA-GMP and Macaulay2/CSDP workflows. No production solver code changed during
this experiment. `source.zip` preserves the measured source, including the
benchmark-only changes that explicitly select and record the arithmetic backend
and label it in the figures.

## Protocol

| Group | Cases | Trials | Accuracy criterion | Budget per trial |
| --- | --- | ---: | --- | --- |
| Balanced | Quartics in 2, 3, 4, 5 variables; k=0 | 3 per workflow/case | Exact SOS and absolute trace error <= 1e-6 | 60 s outer wall |
| Scaled | Quartics in 2, 3, 4 variables; k=6 | 3 per workflow/case | Exact SOS and absolute trace error <= 1e-6 | 60 s outer wall |
| High accuracy | `sqrt2`, `sos_12`, `rotated_sos_6` | 3 per exact/GMP case | Exact primal-dual gap <= 1e-35 | 300 s outer wall |
| M2 controls | Original/rotated binary quartics; k=0,6,12; eight settings | 1 per setting | Exact SOS, with trace error recorded separately | 90 s backend |

There are 105 trials in total. All timed jobs run sequentially, without a
profiler or concurrent test suite. The SOS harness rotates backend order between
repetitions; the high-accuracy harness retains the previous fixed order. Three
samples give descriptive medians and observed min/max ranges, not confidence
intervals. This is a shared workstation, not a controlled performance lab.

The quartic family is `f = (sum_i a_i*x_i^2)^2` with
`a_i = 10^floor(k*i/(n-1))`. Every workflow uses the same full degree-two monomial
Gram basis. Its dimension is `n*(n+1)/2`. The exact solver receives a supplied
strictly feasible rational matrix; numerical solvers initialize themselves.
The analytical optimum is used only by the independent audit. These are
structured known-SOS optimization controls, not SOS discovery or Artin multiplier
searches.

Numerical outputs get a fair opportunity to certify: SDPA-GMP is followed by
exact affine projection, and Macaulay2 `solveSOS` uses CSDP plus its built-in
rational recovery. No numerical backend status alone counts as certification.
The M2 tests do not benchmark `sosdecTernary` or every M2 SDP backend.

Settings match the earlier external comparison. GMP uses `lambdaStar=1e4` for
balanced problems, `1e15` for scaled problems, and `1e25` for high accuracy. The
high-accuracy run requests 65-digit internal stopping settings; native GMP
arithmetic precision is recorded separately. M2 uses CSDP package defaults and
`RoundTol=3` in the main sweeps. Supporting controls vary normalization,
trace/feasibility objectives, and `RoundTol`.

## Timing, memory, and failures

The SOS figures show fresh-worker end-to-end wall time: Python startup/imports,
construction, backend startup, solve, recovery, exact audit, and candidate
export. `summary.md` also reports inner solve/reconstruction times. The
high-accuracy figure instead shows inner solve plus certification time: exact
IPM includes its own certificate check; GMP includes native execution and exact
projection/certification. Common imports, additional audits, and GMP export/parse
work are outside that inner metric. Do not compare these different timing
boundaries as if they measured the same operation.

Memory is the maximum sampled sum of worker and descendant RSS, sampled every
50 ms. It includes interpreters and libraries, may double-count shared pages,
and may miss short peaks. The panels include failed attempts. They do not
establish an algorithmic space advantage or the memory required to finish a
timed-out solve.

The SOS worker reserves ten seconds of the outer limit for startup and cleanup,
giving the exact solver a cooperative 50-second budget. `resource_limit` and
outer `timeout` are distinct unsuccessful outcomes. Failed attempts remain in
the counts and charts; their times are not times to a certified solution.

## Environment and reproducibility

All three workflows run in the same Ubuntu 24.04 WSL environment. The previous
Linux Python packages were copied to a new native `/var/tmp` environment and
only python-flint 0.9.0 was added. The earlier environment and Windows venv were
not changed. `environment.json` and `manifest.json` record package versions,
backend selection, source hashes, commands, and run times. Native executables
are unchanged and hashed in the reports.

All Python workers, including numerical recovery/auditing, use SymPy's FLINT
backend. This changes the exact rational Python arithmetic; it does not change
the native arithmetic inside SDPA-GMP or CSDP. Linux packages and temporary
results reside on native Linux storage; source and the GMP executable remain
in the Windows-mounted project. Complete groups are mirrored into this folder
outside timed trials.

The 99 relevant regression tests passed in this environment before timing.
The runner reloads saved Gram matrices and primal-dual certificates, reparses
M2 transcripts, and verifies archived source hashes after the timed groups.
See `benchmark-tests.txt`, `validation.json`, and `validation.log`. A second
reload audit used the Windows venv with `SYMPY_GROUND_TYPES=gmpy` after all
timed trials finished; `validation-gmp.json` records the same 57 Gram checks,
18 primal-dual checks, and 24 transcript checks on that backend. The successful
exact outputs were also compared with the earlier external run; see
`validation-repeatability.json`.

The earlier WSL comparison uses a different code revision and GMP Python
arithmetic. Differences between dated runs also include workstation conditions
and imports, so their ratios are not controlled estimates of optimization-only
speedup. The separate Windows diagnostics study provides before/after evidence;
Windows timings must not be divided by Linux competitor timings.

## Run it again

From PowerShell in the project directory, enter Linux:

```powershell
wsl -d Ubuntu-24.04
```

Inside WSL, activate the environment created for this run, then choose fresh
output names. Dependencies are already installed:

```bash
cd "/mnt/c/Users/eleme/OneDrive/Desktop/CS Research Track Program/sdp_research_implementation"
source /var/tmp/sdp-flint-comparison-2026-11-29-NAzLwpGN/venv/bin/activate
python benchmarks/rerun_comparisons.py --ground-types flint --output /var/tmp/my_sdp_flint_rerun --mirror-output benchmarks/comparisons/my_sdp_flint_rerun
```

Do not reuse output names: the runner refuses to overwrite an existing series.
The full suite takes several minutes, including cases that reach their limits.
This command runs every group, generates figures, and reloads certificates.
`/var/tmp` is temporary storage; if that environment has been removed, create
and activate a fresh Linux venv and install the dependencies listed in
`environment.json` before rerunning. Keep the installed M2/CSDP and
`tmp/sdpa-gmp/sdpa_gmp` available.

For just the balanced sweep, in the same activated WSL environment:

```bash
SYMPY_GROUND_TYPES=flint python benchmarks/nvar_sos.py --variables 2 3 4 5 --digits 6 --repeats 3 --timeout 60 --output benchmarks/comparisons/my_balanced_rerun/balanced.json
```

Recheck the saved complete series without solving again (also works from the
activated Windows venv):

```bash
python benchmarks/summarize_comparisons.py benchmarks/comparisons/2026-11-29-native-flint --output benchmarks/scratch/recheck_native_flint
```

Regenerate the SOS figures from saved data:

```bash
python benchmarks/nvar_sos.py --plot-only benchmarks/comparisons/2026-11-29-native-flint/balanced.json
python benchmarks/nvar_sos.py --plot-only benchmarks/comparisons/2026-11-29-native-flint/scaled.json
```
