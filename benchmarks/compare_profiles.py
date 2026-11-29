"""Compare certified, unprofiled runs from two profile_solver output directories."""

import argparse
import json
from pathlib import Path
from statistics import median


def compare(before, after, *, allow_backend_change=False):
    """Require the same problem/settings/environment and identical exact results.

    A timed resource limit is not a successful solve. Profile/audit passes are
    checked for correctness too, but excluded from runtime medians.
    """
    keys = ("case", "tolerance", "matrix_dimension", "equality_count", "affine_dimension",
            "independent_equalities", "newton_system", "options", "python", "sympy",
            "ground_types", "platform", "timing_scope")
    for key in keys:
        if key == "ground_types" and allow_backend_change:
            continue
        if before[key] != after[key]:
            raise ValueError(f"Mismatched {key} in {before['case']}")
    passes = before["passes"] + after["passes"]
    if not passes or any(p["status"] != "certified" for p in passes):
        raise ValueError("Every included pass must have a verified certificate")
    for key in ("solution_sha256", "iterations", "phase1_iterations", "phase2_iterations",
                "gap_exact", "max_stored_iterate_bits", "peak_observed_matrix_bits"):
        if len({p[key] for p in passes}) != 1:
            raise ValueError(f"Exact result/trajectory statistic changed: {key}")
    row = {"case": before["case"], "matrix_dimension": before["matrix_dimension"],
           "iterations": passes[0]["iterations"], "identical_exact_solution": True,
           "before_backend": before["ground_types"], "after_backend": after["ground_types"]}
    for label, summary in (("before", before), ("after", after)):
        runs = [p for p in summary["passes"] if p["mode"] == "baseline"]
        if not runs:
            raise ValueError("Need at least one unprofiled baseline on each side")
        row[f"{label}_wall_seconds"] = [p["wall_seconds"] for p in runs]
        row[f"{label}_wall_median"] = median(row[f"{label}_wall_seconds"])
        # Older profiler artifacts lack process CPU time; never invent it.
        if all("cpu_seconds" in p for p in runs):
            row[f"{label}_cpu_seconds"] = [p["cpu_seconds"] for p in runs]
            row[f"{label}_cpu_median"] = median(row[f"{label}_cpu_seconds"])
    row["wall_speedup"] = row["before_wall_median"] / row["after_wall_median"]
    if "before_cpu_median" in row and "after_cpu_median" in row:
        row["cpu_speedup"] = row["before_cpu_median"] / row["after_cpu_median"]
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", type=Path, required=True)
    parser.add_argument("--after", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--no-plots", action="store_true")
    parser.add_argument("--allow-backend-change", action="store_true",
                        help="Explicit backend experiment; retain every other equivalence check")
    parser.add_argument("--before-label", default="Before")
    parser.add_argument("--after-label", default="After")
    args = parser.parse_args()
    before = {p.parent.name: p for p in args.before.glob("*/summary.json")}
    after = {p.parent.name: p for p in args.after.glob("*/summary.json")}
    if not before or before.keys() != after.keys():
        parser.error("Both directories must contain the same nonempty set of cases")
    rows = [compare(json.loads(before[k].read_text()), json.loads(after[k].read_text()),
                    allow_backend_change=args.allow_backend_change) for k in before]
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "comparison.json").write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
    lines = ["| Case | Before median (s) | After median (s) | Wall speedup |",
             "| --- | ---: | ---: | ---: |"]
    lines += [f"| `{r['case']}` | {r['before_wall_median']:.2f} | {r['after_wall_median']:.2f} | {r['wall_speedup']:.2f}x |"
              for r in rows]
    has_cpu = all("cpu_speedup" in r for r in rows)
    if has_cpu:
        lines += ["", "| Case | Before CPU median (s) | After CPU median (s) | CPU speedup |",
                  "| --- | ---: | ---: | ---: |"]
        lines += [f"| `{r['case']}` | {r['before_cpu_median']:.2f} | {r['after_cpu_median']:.2f} | {r['cpu_speedup']:.2f}x |"
                  for r in rows]
    (args.output / "comparison.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    if args.no_plots:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    metrics = [("wall", "Wall seconds")] + ([("cpu", "Process CPU seconds")] if has_cpu else [])
    fig, axes = plt.subplots(len(metrics), 1, figsize=(10, 4 * len(metrics) + 1),
                             layout="constrained", squeeze=False)
    for ax, (metric, title) in zip(axes.flat, metrics):
        for label, offset, color in (("before", -.19, "#778899"), ("after", .19, "#167a73")):
            positions = [i + offset for i in range(len(rows))]
            medians = [r[f"{label}_{metric}_median"] for r in rows]
            errors = [[m - min(r[f"{label}_{metric}_seconds"]) for m, r in zip(medians, rows)],
                      [max(r[f"{label}_{metric}_seconds"]) - m for m, r in zip(medians, rows)]]
            bars = ax.bar(positions, medians, width=.36, label=getattr(args, f"{label}_label"), color=color,
                          yerr=errors, capsize=3)
            ax.bar_label(bars, fmt="%.1f", padding=4, fontsize=9)
        ax.set_xticks(range(len(rows)), [r["case"].replace("_", "\n") for r in rows])
        ax.set_ylabel(f"{title}; lower is better")
        ax.legend()
        ax.set_ylim(0, ax.get_ylim()[1] * 1.12)
    fig.suptitle("Exact SDP solver: identical certified solutions\n"
                 "Unprofiled medians; whiskers show observed min/max")
    for extension in ("png", "svg"):
        fig.savefig(args.output / f"comparison.{extension}", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
