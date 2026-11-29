# Exact-solver diagnostics

These studies compare implementation variants or inspect this solver alone. External solver comparisons are under [comparisons/](../README.md).

| Study | Contents |
| --- | --- |
| [optimization_2026-11-29_native/](optimization_2026-11-29_native/README.md) | Native rational storage, direct Newton solves, workspace reuse, and FLINT: separate code/backend comparisons, profiles, audits, and source archives |
| [profiling_2026-11-24/](profiling_2026-11-24/) | Five cases: baseline timings, profiles, exact iteration audits, matrix snapshots and plots |
| [profiling_unrounded_2026-11-24/](profiling_unrounded_2026-11-24/) | Rounding-disabled resource-limit controls |
| [optimization_2026-11-26/](optimization_2026-11-26/) | Final before/after runs, comparison figure, code snapshots, passing test logs and validation |
| [rounding/](rounding/) | Initial six-step ablation and complete rounded/unrounded experiments on Windows and WSL |
| [nvar_long_budget/](nvar_long_budget/) | Earlier exact-only n=4 run with a larger time budget |

See [PROFILING.md](../PROFILING.md) for analysis and commands. Superseded intermediate optimization runs and incomplete test logs were removed; final validation evidence remains. The original optimization manifest still describes those excluded development artifacts as historical provenance, not as files present today. Its validator is now [validate_optimization.py](../validate_optimization.py).
