"""Regenerate this study's overview and bottleneck figures from saved evidence."""

import csv
import json
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
CASES = ["sqrt2", "offcenter_trace", "dense_0", "rotated_sos_6", "quartic_n3_k0", "quartic_n5_k0"]
VARIANTS = ["before_gmp", "after_gmp", "after_flint"]
LABELS = ["Before · GMP", "New code · GMP", "New code · FLINT"]
COLORS = ["#8794a5", "#178278", "#c26c23"]


def main():
    from sys import path
    path.insert(0, str(ROOT.parents[1]))
    from compare_profiles import compare
    from profile_solver import plot_case

    summaries = {v: {c: json.loads((ROOT/v/f"{c}-rounded"/"summary.json").read_text())
                     for c in CASES} for v in VARIANTS}
    # Refuse to make performance plots from failed or different exact results.
    for case in CASES:
        compare(summaries["before_gmp"][case], summaries["after_gmp"][case])
        compare(summaries["before_gmp"][case], summaries["after_flint"][case], allow_backend_change=True)

    fig, axes = plt.subplots(2, 1, figsize=(12, 10), layout="constrained")
    table = []
    for ax, metric, title in zip(axes, ["wall", "cpu"], ["Wall time", "Process CPU time"]):
        for vi, (variant, label, color) in enumerate(zip(VARIANTS, LABELS, COLORS)):
            samples = [[p[f"{metric}_seconds"] for p in summaries[variant][c]["passes"] if p["mode"] == "baseline"]
                       for c in CASES]
            values = [median(s) for s in samples]
            bars = ax.bar([i + (vi-1)*.27 for i in range(len(CASES))], values, width=.25,
                          color=color, label=label,
                          yerr=[[m-min(s) for m, s in zip(values, samples)],
                                [max(s)-m for m, s in zip(values, samples)]], capsize=2)
            ax.bar_label(bars, labels=[f"{v:.2f}" for v in values], padding=5, fontsize=8)
            for case, value in zip(CASES, values):
                table.append({"variant": variant, "case": case, "metric": metric, "median_seconds": value})
        ax.set_xticks(range(len(CASES)), [c.replace("_", "\n") for c in CASES])
        ax.set(yscale="log", ylabel="Seconds (log scale); lower is better", title=title)
        ax.set_ylim(top=ax.get_ylim()[1]*2.2)
        ax.legend(loc="upper left")
        ax.grid(axis="y", alpha=.18)
    fig.suptitle("Same exact solutions: code and backend comparison\n"
                 "Windows · absolute gap 1e-6 · three unprofiled solves per bar\n"
                 "Whiskers: observed min/max. No external-solver timings.", fontsize=12)
    for extension in ("png", "svg"):
        fig.savefig(ROOT/f"overview.{extension}", dpi=170)
    plt.close(fig)

    components = ["Newton steps", "Continued fractions", "Other rounding work", "Other solver work"]
    bottlenecks = []
    fig, axes = plt.subplots(2, 1, figsize=(12, 8), layout="constrained", sharex=True)
    for ax, variant, label in zip(axes, VARIANTS[1:], LABELS[1:]):
        values = [[] for _ in components]
        for case in CASES:
            summary = summaries[variant][case]
            prof = next(p for p in summary["passes"] if p["mode"] == "profile")
            # Both the optimizer and the new factorization have a solve()
            # method. Only solver.py:solve is the total for stage percentages.
            functions = {f["function"]: f for f in prof["profile_functions"]
                         if f["function"] != "solve" or f["file"].replace("\\", "/").rsplit("/", 1)[-1] == "solver.py"}
            total = functions["solve"]["cumulative_seconds"]
            newton, rounding, cf = (functions[n]["cumulative_seconds"]
                                    for n in ("newton_step", "round_iterate", "diophantine"))
            assert newton + rounding <= total + 1e-6 and cf <= rounding + 1e-6
            shares = [100*t/total for t in (newton, cf, rounding-cf, total-newton-rounding)]
            for column, share in zip(values, shares):
                column.append(share)
            with (ROOT/variant/f"{case}-rounded"/"functions.csv").open(newline="", encoding="utf-8") as stream:
                detail = list(csv.DictReader(stream))
            own = [r for r in detail if "sdp_ipm" in r["file"]]
            bottlenecks.append({"variant": variant, "case": case, "profile_seconds": total,
                                "stage_percent": dict(zip(components, shares)),
                                "own_functions_by_cumulative": own[:20],
                                "top_self_time": sorted(detail, key=lambda r: float(r["self_seconds"]), reverse=True)[:15]})
        left = [0.] * len(CASES)
        for name, column, color in zip(components, values, ["#4276ab", "#c75248", "#64a77d", "#aaaeb4"]):
            ax.barh(range(len(CASES)), column, left=left, label=name, color=color)
            left = [a+b for a, b in zip(left, column)]
        ax.set_yticks(range(len(CASES)), CASES)
        ax.invert_yaxis()
        ax.set(title=label, xlim=(0, 100))
    axes[-1].set_xlabel("Percent of separately profiled solve time (includes profiler overhead)")
    axes[0].legend(ncol=4, loc="lower center", bbox_to_anchor=(.5, 1.12), fontsize=9)
    fig.suptitle("Remaining work after optimization\n"
                 "Disjoint stages; continued fractions are separated from other rounding work.", fontsize=12)
    for extension in ("png", "svg"):
        fig.savefig(ROOT/f"bottlenecks.{extension}", dpi=170)
    plt.close(fig)
    (ROOT/"bottlenecks.json").write_text(json.dumps(bottlenecks, indent=2)+"\n", encoding="utf-8")
    # Re-render iteration figures using the corrected top-level solve selector.
    for variant in VARIANTS[1:]:
        for case in CASES:
            plot_case(ROOT/variant/f"{case}-rounded", summaries[variant][case])
    with (ROOT/"overview.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(table[0]))
        writer.writeheader()
        writer.writerows(table)


if __name__ == "__main__":
    main()
