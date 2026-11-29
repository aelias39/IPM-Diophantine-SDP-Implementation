# November 29: comparisons after optimization

The optimized exact solver versus SDPA-GMP with exact projection and Macaulay2/CSDP with rational recovery. **105 trials**, including failures and controls. The original measured data and source archive are unchanged.

| Comparison | Figure | Data |
| --- | --- | --- |
| Balanced quartics, 2–5 variables | [PNG](balanced-k0.png) / [SVG](balanced-k0.svg) | [JSON](balanced.json) / [CSV](balanced.csv) |
| Scaled quartics, 2–4 variables | [PNG](scaled-k6.png) / [SVG](scaled-k6.svg) | [JSON](scaled.json) / [CSV](scaled.csv) |
| Exact absolute gap <= 1e-35 | [PNG](high_accuracy.png) / [SVG](high_accuracy.svg) | [JSON](high_accuracy.json) |
| Supporting M2 formulation controls | [Control table](summary.md#macaulay2csdp-controls) | [JSON](m2_controls.json) |

![Balanced variable-count comparison](balanced-k0.png)

![Coefficient-scaled comparison](scaled-k6.png)

![High-accuracy comparison](high_accuracy.png)

See [the numerical summary](summary.md), [methods and rerun commands](METHODS.md), and [interpretation](../../REPORT.md#november-29-external-comparisons-after-optimization). The `*-raw/` directories contain individual trials, including failed attempts; logs, environment, manifest, validation and source archive document the run. The M2-only controls support the paired `rotated_sos_6` result and check representation/settings sensitivity.

The exact solver now completes the balanced sweep under the tested limit; GMP remains faster. The scaled sweep still reaches exact-solver resource limits. These are supplied-start, known-SOS optimization experiments, not a general solver ranking or SOS discovery test.
