# November 29: optimized FLINT solver versus external solvers

The current exact rational IPM, using FLINT, compared with SDPA-GMP plus exact
projection and Macaulay2 1.22/CSDP plus rational recovery. All workflows run in
the same Ubuntu WSL environment. This series follows the native arithmetic
optimization and preserves the earlier comparison separately. All **105 trials**
finished; unsuccessful outcomes are retained.

| Comparison | Figure | Data |
| --- | --- | --- |
| Balanced quartics, 2-5 variables | [PNG](balanced-k0.png) / [SVG](balanced-k0.svg) | [JSON](balanced.json) / [CSV](balanced.csv) |
| Scaled quartics, 2-4 variables, k=6 | [PNG](scaled-k6.png) / [SVG](scaled-k6.svg) | [JSON](scaled.json) / [CSV](scaled.csv) |
| Exact absolute primal-dual gap <= 1e-35 | [PNG](high_accuracy.png) / [SVG](high_accuracy.svg) | [JSON](high_accuracy.json) |
| Supporting M2 formulation controls | [Table](summary.md#macaulay2csdp-controls) | [JSON](m2_controls.json) |

See [the complete tables](summary.md), [methods and exact rerun commands](METHODS.md),
and [saved-artifact verification](validation.json). Raw candidates, solver
transcripts, settings, failed attempts, environment, command manifest, test log,
and measured source archive are kept in this folder.

## Balanced problems

All **36/36 trials** certified the polynomial identity, PSD, and the absolute
trace target of 1e-6. Median end-to-end wall seconds, three trials per entry:

| Variables | Exact IPM + FLINT | SDPA-GMP + recovery | Macaulay2/CSDP |
| ---: | ---: | ---: | ---: |
| 2 | 2.81 | 1.39 | 3.97 |
| 3 | 4.80 | 1.25 | 2.66 |
| 4 | 14.03 | 1.41 | 2.81 |
| 5 | 45.94 | 1.87 | 3.17 |

![Balanced variable-count comparison](balanced-k0.png)

The exact solver remains substantially slower as the Gram matrix grows. On the
five-variable case, its end-to-end median is about 24.6 times GMP's and 14.5
times M2's. Inner solve/reconstruction medians are 44.42, 0.384, and 1.685
seconds respectively. The exact solver still takes 780 short-step iterations.

The five-variable sampled process-tree RSS medians are about 80.0 MiB for exact
IPM, 72.9 MiB for GMP, and 167.3 MiB for M2. These include interpreter/library
overhead and may double-count shared pages. They show lower process-tree RSS
than M2 for this workload, not an algorithmic space advantage; GMP uses less
sampled RSS here.

All 12 balanced exact trials returned the same rational Gram matrices and
iteration counts as the earlier external comparison. This is evidence that
the implementation changes preserve these results.

## Scaled problems

There are **21/27 target successes**. All three workflows certify the two-variable
case. At three and four variables the exact solver reaches its cooperative
50-second budget in every repetition; GMP and M2 certify all those trials.
The outer wall limit remains 60 seconds, as in the earlier comparison.

![Coefficient-scaled comparison](scaled-k6.png)

The three successful scaled exact trials also match the earlier rational
matrices and iteration counts. Failed-attempt times stay visible as crosses;
they are not times to a certified solution. The new kernels have not removed
this scaled-case limitation under the tested budget.

## High accuracy

All **18/18 trials** produced exact primal-dual certificates at absolute gap
1e-35. Median inner solve plus certification seconds:

| Case | Exact IPM + FLINT | SDPA-GMP + projection/check |
| --- | ---: | ---: |
| `sqrt2` | 7.724 | 0.062 |
| `sos_12` | 15.713 | 0.078 |
| `rotated_sos_6` | 20.760 | 0.354 |

![High-accuracy comparison](high_accuracy.png)

These timings exclude common imports and extra audits, unlike the end-to-end
SOS figures above. The rotated case varied considerably: exact times ranged
from 12.08 to 24.21 seconds and GMP plus certification from 0.056 to 0.412
seconds. All samples are retained. This small shared-workstation experiment
does not justify a precise universal speed ratio.

## Macaulay2 controls

The 24 formulation controls give **10 exact SOS certificates**. The rotated
binary quartics at k=6 and k=12 fail rational certification under all six tested
settings, including normalization and a larger `RoundTol`. Original trace
formulations certify at all three scales; the unscaled rotated controls also
certify. The complete transcript outcomes are in [the control table](summary.md#macaulay2csdp-controls).

The paired `rotated_sos_6` high-accuracy experiment certifies with both our
solver and SDPA-GMP. Thus this remains a concrete reliability example against
the tested M2/CSDP recovery pipeline, not an advantage over SDPA-GMP or proof
that all Macaulay2 methods fail. A numerical "feasible" status without a
verified rational certificate is not accepted as an exact SOS answer.

## Verification

The **99 regression tests** passed before timing. Independent reload audits in
[Linux/FLINT](validation.json) and [Windows/GMP](validation-gmp.json) each
rechecked 57 successful Gram certificates, 18 primal-dual certificates, and 24
M2 transcripts. All archived and current measured-source hashes match.

All **24 successful exact trials** match the earlier external run's rational
outputs and iteration counts: 12 balanced, 3 scaled, and 9 high-accuracy trials.
The [repeatability record](validation-repeatability.json) states what was
compared. These counts include repetitions, not 24 different problem instances.

## Interpretation

These measurements do not show a speed advantage over SDPA-GMP. The exact
solver beats M2's end-to-end time on the smallest balanced case, but M2 is
faster on the larger ones. The families are structured known-SOS optimization
controls with a supplied strict starting point for the exact solver.

The new five-variable time is higher than the historical WSL median of 31.62
seconds. These dated runs change both the implementation/backend and workstation
conditions; they do not isolate the effect of an optimization. The separate
[Windows before/after study](../../diagnostics/optimization_2026-11-29_native/README.md)
provides controlled implementation comparisons within its stated limitations.
Its Windows timings must not be divided by these Linux competitor timings.
