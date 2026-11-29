# Rerunning the external comparisons after optimization

The production solver is unchanged in this experiment. This reruns the current
optimized solver against the existing SDPA-GMP executable and Macaulay2/CSDP
installation, using the existing benchmark adapters and exact audits.

## Experiments

| Report | Cases | Repetitions | Target | Limit per trial |
| --- | --- | ---: | --- | ---: |
| `balanced.json` | Quartics in 2, 3, 4, 5 variables, k=0; all three workflows | 3 | Absolute trace error <= 1e-6 | 60 s wall |
| `scaled.json` | Quartics in 2, 3, 4 variables, k=6; all three workflows | 3 | Absolute trace error <= 1e-6 | 60 s wall |
| `high_accuracy.json` | `sqrt2`, `sos_12`, `rotated_sos_6`; exact IPM and GMP | 3 | Exact primal-dual gap <= 1e-35 | 300 s worker limit |
| `m2_controls.json` | Original/rotated binary quartics, k=0,6,12; eight settings | 1 per setting | Exact SOS feasibility, plus recorded trace error | 90 s backend limit |

The two variable-count sweeps use the same full degree-two monomial Gram basis
for every backend. A successful trial must pass exact coefficient identity,
exact positive semidefiniteness, and the absolute trace target. The analytical
optimum is used only in this independent audit. The exact solver is supplied a
strictly feasible start; the numerical solvers initialize themselves. These
are structured, known-SOS optimization controls, not unknown nonnegativity
problems or Artin multiplier searches.

The SOS workflows are exact rational IPM, SDPA-GMP followed by exact affine
projection, and Macaulay2 `solveSOS` with CSDP and built-in rational recovery.
This is not a benchmark of `sosdecTernary` or every Macaulay2 backend. GMP uses
the same settings as the earlier experiments: the balanced sweep uses
`lambdaStar=1e4`, the scaled sweep `1e15`, and the high-accuracy sweep `1e25`
with 65-digit internal stopping settings. Actual arithmetic precision and
backend output are recorded separately. Macaulay2/CSDP retains its package
defaults with `RoundTol=3` in the main sweeps. The controls vary normalization,
trace/feasibility objectives, and `RoundTol` as in `research_controls.py`.

## Timing and failures

All benchmark jobs run sequentially in the same Ubuntu WSL environment without
profiling or concurrent test runs. SOS backend order rotates between repeats.
The high-accuracy harness retains its earlier fixed backend ordering. Three
samples provide descriptive medians and observed ranges, not confidence
intervals or a general solver ranking.

SOS end-to-end timing includes fresh Python startup/imports, construction,
backend startup, solve, recovery, exact audit, and candidate export. Inner
solve/reconstruction times are reported separately. The high-accuracy chart
uses inner times: the exact solve includes its own certificate check; GMP's
time adds native execution and exact projection/certification. Common imports
and the additional audit are excluded; GMP input export/output parsing are
also outside that inner metric. Do not compare the two timing columns
or charts as if they measured the same boundary.

Memory panels show the maximum sampled sum of process-tree RSS, including
Python/Macaulay2 and potentially counting shared pages twice. Failed attempts
are included, so their memory is not the memory needed to finish a solve. These
panels do not establish an algorithmic space advantage.

The SOS exact worker reserves 10 seconds from the outer timeout for startup
and cleanup, as before. Thus a `resource_limit` caused by its cooperative
budget is distinct from an outer `timeout`; both are unsuccessful under the
tested budget. Backend status alone is never accepted as an exact certificate.
Failed or incomplete attempts remain in the counts and plots. Their elapsed
time is not treated as time to a certified solution.

Two earlier attempts were excluded: a partial run hit a OneDrive/WSL file
replacement error, and another run lost its `/tmp` directory before the independent
reload audit. The cause of that removal was not established. Superseded partial
outputs and separate incident notes were removed during organization; this folder
contains only the final, independently verified comparison and its controls.

Final outputs and a copy of the existing Python packages reside on native
Linux `/var/tmp` storage. No packages were installed or upgraded. Source code
and the GMP executable remain in the original Windows-mounted workspace;
Macaulay2/CSDP use their existing Linux installation. Complete experiment groups
are checkpointed into the durable comparison folder before the next group starts, and the reload
audit runs before the main WSL invocation exits. Checkpoint copies are outside
timed trials. The package and output locations differ from historical runs,
so historical end-to-end ratios are not controlled measurements of code
optimization alone. Native package storage also reduces import overhead for
all three Python-based workflows.

The existing 46 benchmark/adapter tests passed on Windows and the original WSL
environment before the first suite. WSL emitted a pytest cache permission
warning on the Windows mount; it did not affect those test results. The same
tests are rerun using the native package copy with the cache provider disabled
before final timing, with output saved in `benchmark-tests.txt`. Saved
candidates and certificates are then reloaded and checked by `benchmarks/summarize_comparisons.py`,
which also reparses M2 transcripts and verifies the measured source archive.
Working-tree differences are now reported separately, since paths and CLI defaults
were updated during organization; the original source archive is immutable. `source.zip` preserves the measured solver and benchmark code.

## Reproduce

From PowerShell in the project directory, archive the existing WSL packages
using Windows file access, then enter Ubuntu. This avoids copying thousands of
individual files across the Windows/Linux boundary:

```powershell
.\.venv\Scripts\Activate.ps1
python -m zipfile -c tmp/benchmark-wsl-site-packages.zip tmp/venv-wsl/lib/python3.12/site-packages
wsl -d Ubuntu-24.04
```

Then in the WSL shell, make a native environment with those same packages and
run the suite. The paths below must be fresh for a new experiment:

```bash
cd "/mnt/c/Users/eleme/OneDrive/Desktop/CS Research Track Program/sdp_research_implementation"
python3 -m venv --without-pip /var/tmp/my_sdp_environment
python3 -m zipfile -e tmp/benchmark-wsl-site-packages.zip /var/tmp/my_sdp_environment/lib/python3.12
source /var/tmp/my_sdp_environment/bin/activate
python -m pytest -p no:cacheprovider tests/test_nvar_benchmark.py tests/test_macaulay2_audit.py tests/test_benchmark_certification.py tests/test_sdpa.py -q
python benchmarks/rerun_comparisons.py --output /var/tmp/my_sdp_comparison --mirror-output benchmarks/comparisons/my_sdp_comparison
```

These commands match the installed Python 3.12 WSL environment. Use fresh output
names on later runs. The suite takes several minutes and may take longer when
trials reach their limits. No dependencies need downloading or reinstalling.
`manifest.json` records the exact commands, source
hashes, and run times; the JSON reports, raw directories, and logs preserve
individual trial results. The runner invokes the summarizer automatically to
generate `summary.md`, `summary.json`,
`validation.json`, and the high-accuracy PNG/SVG chart. The SOS harness generates
its own PNG/SVG charts and CSV tables automatically.

## Recheck after organization

The final dataset was moved as a unit from `comparison_2026-11-29/final/`.
Measured JSON, CSV, transcripts, figures, manifests, and `source.zip` remain
unchanged. Historical absolute paths in those records are provenance; local
candidate loading uses the report directory. Use a separate output directory
for a new audit so the original validation record stays intact:

```bash
python benchmarks/summarize_comparisons.py benchmarks/comparisons/2026-11-29-post-optimization --output benchmarks/scratch/recheck_latest
```
