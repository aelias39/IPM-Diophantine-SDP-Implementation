# November 6: earlier n-variable comparisons

Exact IPM, SDPA-GMP with exact projection, and Macaulay2/CSDP, before the later solver optimizations. The balanced sweep has 24 trials; the scaled sweep has nine. Failure records remain included.

| Comparison | Figure | Data |
| --- | --- | --- |
| Balanced, n=2..5, k=0 | [PNG](nvar_balanced-k0.png) / [SVG](nvar_balanced-k0.svg) | [JSON](nvar_balanced.json) / [CSV](nvar_balanced.csv) |
| Scaled, n=2..4, k=6 | [PNG](nvar_scaled-k6.png) / [SVG](nvar_scaled-k6.svg) | [JSON](nvar_scaled.json) / [CSV](nvar_scaled.csv) |

![Balanced sweep](nvar_balanced-k0.png)

![Scaled sweep](nvar_scaled-k6.png)

Raw trials are alongside their reports. See [the historical interpretation](../../REPORT.md#growing-n-variable-sos-comparisons). These figures use end-to-end times, including import/startup overhead. Environment/storage differences prevent interpreting ratios to November 29 as isolated code speedups.

The exact-only longer run is in [diagnostics](../../diagnostics/nvar_long_budget/); the superseded integration pilot was removed. To recheck the successful saved candidates, from the project directory:

```bash
python benchmarks/nvar_sos.py --check benchmarks/comparisons/2026-11-06-nvar/nvar_balanced.json
python benchmarks/nvar_sos.py --check benchmarks/comparisons/2026-11-06-nvar/nvar_scaled.json
```
