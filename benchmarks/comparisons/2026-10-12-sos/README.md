# October 12 SOS comparison series and accompanying controls

This groups the original WSL exact-versus-GMP comparison with the exact-versus-Macaulay2 SOS experiments and their subsequent formulation controls. These use the earlier implementation. Figures were generated from the retained measurements during the November 29 organization; no new timings were measured.

| Comparison | Figure | Measured evidence |
| --- | --- | --- |
| 35-digit exact certification, three trials per case/workflow | [PNG](gmp_comparison.png) / [SVG](gmp_comparison.svg) | [Exact IPM and GMP](gmp_comparison.json), `gmp_comparison-raw/` |
| Rotated SOS certificate outcomes at k=6,12 | [PNG](macaulay2_comparison.png) / [SVG](macaulay2_comparison.svg) | [Exact IPM](rotated_exact.json), [Macaulay2](macaulay2_results.json), corresponding `*-raw/` directories |
| Formulation/recovery controls supporting that contrast | [Report and table](../../REPORT.md#controls-beyond-one-failing-default-call) | [56 settings](research_controls.json), `research_controls-raw/` |

![Exact versus GMP](gmp_comparison.png)

![Exact versus Macaulay2 certificate outcomes](macaulay2_comparison.png)

GMP is faster even after exact projection/checking. Macaulay2/CSDP fails to return exact SOS certificates on the tested rotated representation, while changing variables back rescues it. Exact IPM receives a supplied strict start. The certificate-outcome figure is not a matched-accuracy timing comparison: exact runs also prove gap <= 1e-20; M2 outcomes concern SOS feasibility.

The original M2 report includes SDPA interface errors. These are supporting diagnostics within this comparison, not SDPA-GMP results or a clean backend performance ranking. Default-setting GMP pilots and redundant smoke checks were removed; the full tuned, paired experiment and its settings remain. See [methods and interpretation](../../REPORT.md#october-12-update-actual-macaulay2-and-sdpa-gmp-runs).
