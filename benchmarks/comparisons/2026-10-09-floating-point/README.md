# October 9: floating-point accuracy comparison

The original Windows comparison of exact IPM, Clarabel, SCS and standard SDPA 7.3.9. [results.json](results.json) contains the common absolute target 1e-35 and explicitly skipped GMP entries. This is a single-trial accuracy demonstration, not a performance ranking.

![Accuracy outcomes](accuracy_comparison.png)

[SVG figure](accuracy_comparison.svg). The figure was generated from the saved measurements during the November 29 organization. It uses the recorded original-data numerical audit; the exact solver additionally supplies exact primal-dual certificates.

[ordinary_accuracy.json](ordinary_accuracy.json) and [sdpa_results.json](sdpa_results.json) are the 1e-6 positive controls used to interpret this comparison. They show that numerical methods succeed on the easy cases at ordinary precision. They are not new exact-versus-numerical timing comparisons. Raw SDPA output and the four exact certificates remain in this folder.

See [interpretation and limitations](../../REPORT.md#earlier-windows-experiments-october-9). The exact solver has a supplied strict start. Failing a 1e-35 absolute audit is not by itself evidence that a numerical solver violates its stopping rules. Original command paths remain recorded in JSON; [the relocation map](../../ORGANIZATION.json) locates their current artifacts.
