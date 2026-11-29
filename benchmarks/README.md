# Benchmark results

Start with the **[November 29 FLINT comparisons](comparisons/2026-11-29-native-flint/README.md)** for the current optimized solver. Each dated folder holds figures, measured reports, and the raw evidence for that comparison series. Failed trials and useful positive controls are included.

The [native arithmetic optimization study](diagnostics/optimization_2026-11-29_native/README.md)
has separate Windows before/after figures and profiles. The newest external
comparison now measures that revision with FLINT in WSL alongside SDPA-GMP
and Macaulay2/CSDP. Older external measurements remain historical results.

| Comparison series | Workflows | Figures and results |
| --- | --- | --- |
| [2026-11-29: native arithmetic + FLINT](comparisons/2026-11-29-native-flint/README.md) | Current exact IPM + FLINT, SDPA-GMP + projection, Macaulay2/CSDP | Balanced and scaled SOS; 35-digit accuracy; M2 controls |
| [2026-11-29: after optimization](comparisons/2026-11-29-post-optimization/README.md) | Exact IPM, SDPA-GMP + projection, Macaulay2/CSDP | Balanced and scaled n-variable SOS; 35-digit accuracy; M2 controls |
| [2026-11-06: earlier n-variable sweeps](comparisons/2026-11-06-nvar/README.md) | Same three workflows, earlier code/environment | Balanced and scaled SOS |
| [2026-10-12: SOS certification study](comparisons/2026-10-12-sos/README.md) | Exact IPM versus GMP and Macaulay2/CSDP | High-accuracy timing and rotated-polynomial certificate outcomes; accompanying formulation controls |
| [2026-10-09: floating-point comparison](comparisons/2026-10-09-floating-point/README.md) | Exact IPM, Clarabel, SCS, standard SDPA | Absolute-accuracy outcomes and ordinary-accuracy positive controls |

[REPORT.md](REPORT.md) explains findings and limitations. [diagnostics/](diagnostics/README.md) contains profiling, before/after optimization, rounding ablations, and the longer exact-only run. These are separate from external-solver comparisons.

## Running a new comparison

From the project directory in an activated WSL environment, choose a **fresh** run folder:

```bash
python benchmarks/nvar_sos.py --variables 2 3 --digits 6 --repeats 3 --timeout 60 --output benchmarks/comparisons/my_run/balanced.json
python benchmarks/nvar_sos.py --check benchmarks/comparisons/my_run/balanced.json
python benchmarks/nvar_sos.py --plot-only benchmarks/comparisons/my_run/balanced.json
```

The harness places figures, CSV/JSON, and `balanced-raw/` beside one another. Use the [complete-suite instructions](comparisons/2026-11-29-native-flint/METHODS.md#run-it-again) to repeat the current FLINT comparisons, including SDPA-GMP and Macaulay2. Timed runs should run sequentially.

To recheck the latest saved run on Windows, with `.venv` activated:

```bash
python benchmarks/summarize_comparisons.py benchmarks/comparisons/2026-11-29-native-flint --output benchmarks/scratch/recheck_latest
```

This verifies saved certificates/transcripts and the archived measured source. It reports working-tree differences separately: moving scripts or changing their default output locations does not rewrite historical source hashes. New analysis goes into `scratch/`, preserving the original summaries and source archive.

To regenerate the October figures from saved measurements, without solving again:

```bash
python benchmarks/plot_comparison_history.py
```

## What belongs where

- `comparisons/<run>/`: published comparisons with this solver, figures, and their supporting raw outputs, settings, certificates, and controls.
- `diagnostics/<study>/`: exact-solver profiling, internal ablations, and optimization validation.
- `scratch/`: disposable local outputs; all individual harness defaults now use this ignored directory. Use explicit `--output` paths for a comparison you intend to retain.
- Python/M2/shell files in this directory: reusable harnesses and examples, separate from measured results.

Superseded pilots, one-off demos, an interrupted comparison, intermediate optimization runs, and regenerable caches were removed. Standalone baseline outputs were retained only where they support a documented comparison or positive control. The installed environments, external-solver binaries, research PDFs, and production solver were preserved.

[ORGANIZATION.json](ORGANIZATION.json) records moves, removed paths and reasons, and the byte-for-byte relocation check. Original JSON, CSV, manifests, and transcripts retain recorded paths and commands as provenance; they are not current filesystem pointers. Apply the listed moves in order to locate a historical path. All retained files matched their original SHA-256 immediately after moving; documentation and helper scripts were then updated for this layout.
