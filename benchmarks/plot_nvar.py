"""Static, exportable plots of ACTUAL benchmark trials, including failures."""

import csv
import json
import math
import os
from pathlib import Path
from statistics import median
import sys


LABELS = {"exact": "Exact rational IPM", "SDPA-GMP": "SDPA-GMP + recovery", "M2-CSDP": "Macaulay2 / CSDP"}
COLORS = {"exact": "#007C91", "SDPA-GMP": "#B75B00", "M2-CSDP": "#6B4C9A"}


def group_summary(rows):
    """Keep missing/skipped runs distinct from attempted failures and successes."""
    attempted = [r for r in rows if r["status"] != "skipped"]
    success = [r for r in attempted if r.get("verified_target")]
    return {"attempted": len(attempted), "successes": len(success),
            "sos_successes": sum(bool(r.get("exact_sos")) for r in attempted),
            "success_seconds": [r["wall_seconds"] for r in success],
            "failed_seconds": [r["wall_seconds"] for r in attempted if not r.get("verified_target")],
            "memory_mib": [r["sampled_tree_rss_bytes"]/2**20 for r in attempted
                           if r.get("sampled_tree_rss_bytes") is not None]}


def plot_report(path):
    # Keep the font/config cache in the project's ignored, writable directory.
    os.environ.setdefault("MPLCONFIGDIR", str(Path(__file__).resolve().parents[1] / "tmp" / f"matplotlib-{sys.platform}"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.lines import Line2D
    import numpy as np

    path = Path(path)
    report = json.loads(path.read_text(encoding="utf-8"))
    if report.get("format") != "nvar-sos-benchmark-v1":
        raise ValueError("Expected an nvar SOS benchmark report")
    rows = report["results"]
    labels = dict(LABELS)
    backends = {r.get("arithmetic_backend") for r in rows if r["solver"] == "exact"}
    if backends == {"flint"}:
        labels["exact"] += " (FLINT)"
    csv_path = path.with_suffix(".csv")
    columns = ["nvariables", "scale_exponent", "polynomial_degree", "gram_dimension", "constraints",
               "affine_dimension", "solver", "repetition", "tolerance", "status", "verified_target",
               "exact_sos", "objective_gap_approx", "wall_seconds", "solve_and_reconstruction_seconds",
               "construction_seconds", "audit_seconds", "sampled_tree_rss_bytes", "iterations",
               "precision_bits", "gram_encoding_bits", "max_stored_iterate_bits", "raw_directory", "error"]
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titleweight": "bold", "svg.fonttype": "none"})
    outputs = [csv_path]
    for exponent in sorted({r["scale_exponent"] for r in rows}):
        subset = [r for r in rows if r["scale_exponent"] == exponent]
        variables = sorted({r["nvariables"] for r in subset})
        solvers = [s for s in LABELS if any(r["solver"] == s for r in subset)]
        groups = {(s, n): group_summary([r for r in subset if r["solver"] == s and r["nvariables"] == n])
                  for s in solvers for n in variables}
        fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.3))
        ax, heat, mem, size = axes.flat
        x = np.arange(len(variables), dtype=float)
        ticklabels = [f"{n}\n({math.comb(n+1, 2)})" for n in variables]
        handles = []
        any_success = False
        for index, solver in enumerate(solvers):
            color = COLORS[solver]
            offset = (index-(len(solvers)-1)/2)*.10
            values = [groups[solver, n]["success_seconds"] for n in variables]
            medians = [median(v) if v else np.nan for v in values]
            errors = [[median(v)-min(v) if v else 0 for v in values],
                      [max(v)-median(v) if v else 0 for v in values]]
            if any(values):
                any_success = True
                ax.errorbar(x+offset, medians, yerr=errors, marker="o", color=color,
                            linewidth=1.7, capsize=3, markersize=6)
            failures = [groups[solver, n]["failed_seconds"] for n in variables]
            ax.scatter([a+offset for a, v in zip(x, failures) if v],
                       [median(v) for v in failures if v], marker="x", s=65, color=color)
            memory = [groups[solver, n]["memory_mib"] for n in variables]
            mem.plot(x+offset, [median(v) if v else np.nan for v in memory],
                     "o-", color=color, linewidth=1.7, markersize=5)
            handles.append(Line2D([], [], color=color, marker="o", label=labels[solver]))
        ax.set_title("Time to verified trace target", loc="left")
        ax.set_ylabel("End-to-end wall time (seconds, log scale)")
        ax.set_yscale("log")
        ax.grid(axis="y", alpha=.2, which="both")
        ax.legend(handles=handles+[Line2D([], [], color="#444444", marker="x", linestyle="none",
                                          label="Unsuccessful attempt (not a solve time)")],
                  fontsize=8, loc="best")
        if not any_success:
            ax.text(.5, .45, "No verified target successes", transform=ax.transAxes, ha="center")
        ax.text(0, -.34, "Circles: successful median; bars: min–max. Crosses: failed-attempt median.",
                transform=ax.transAxes, fontsize=8, color="#444444")
        rates = np.array([[groups[s, n]["successes"]/groups[s, n]["attempted"]
                           if groups[s, n]["attempted"] else np.nan for n in variables] for s in solvers])
        cmap = LinearSegmentedColormap.from_list("verified", ["#F4E2D5", "#B8DDD7", "#177E89"])
        cmap = cmap.with_extremes(bad="#EEEEEE")
        heat.imshow(rates, vmin=0, vmax=1, cmap=cmap, aspect="auto")
        for i, solver in enumerate(solvers):
            for j, n in enumerate(variables):
                g = groups[solver, n]
                label = (f"{g['successes']}/{g['attempted']} target\n{g['sos_successes']}/{g['attempted']} SOS"
                         if g["attempted"] else "Not run")
                heat.text(j, i, label, ha="center", va="center", fontsize=10,
                          color="white" if g["attempted"] and g["successes"]/g["attempted"] > .7 else "#222222")
        heat.set_title("Exact verification: successes / attempts", loc="left")
        heat.set_yticks(range(len(solvers)), [labels[s] for s in solvers], fontsize=9)
        heat.text(0, -.34, "Target = exact SOS + absolute trace gap. SOS alone does not certify optimality.",
                  transform=heat.transAxes, fontsize=8, color="#444444")
        mem.set_title("Sampled process-tree RSS", loc="left")
        mem.set_ylabel("Median RSS sum across processes (MiB)")
        mem.grid(axis="y", alpha=.2)
        mem.text(0, -.34, "All attempts; 50 ms samples; includes Python / M2; shared pages may count twice.",
                 transform=mem.transAxes, fontsize=8, color="#444444")
        dims = [math.comb(n+1, 2) for n in variables]
        constraints = [math.comb(n+3, 4) for n in variables]
        size.plot(x, dims, "o-", color="#2A5268", label="Gram matrix dimension N")
        size.plot(x, constraints, "s--", color="#A76138", label="Coefficient equalities m")
        size.plot(x, [N*(N+1)//2-m for N, m in zip(dims, constraints)], "^:",
                  color="#696969", label="Free affine coordinates")
        size.set_title("Growth of the same SDP representation", loc="left")
        size.set_yscale("log")
        size.set_ylabel("Count (log scale)")
        size.grid(axis="y", alpha=.2)
        size.legend(fontsize=9)
        for axis in axes.flat:
            axis.set_xticks(x, ticklabels)
            axis.set_xlabel("Polynomial variables n  (Gram dimension N)")
            axis.set_xlim(-.4, len(variables)-.6 if len(variables) > 1 else .4)
        settings = report["settings"]
        fig.suptitle(f"Growing SOS problems: quartics in {min(variables)}–{max(variables)} variables", x=.06,
                     ha="left", fontsize=19, fontweight="bold", y=.98)
        fig.text(.06, .934,
                 f"Coefficient-weight scale k={exponent}  |  absolute trace target 10^(-{settings['digits']})  |  "
                 f"{settings['repeats']} trial(s) per solver/case  |  {settings['timeout']:g} s wall limit",
                 fontsize=11, color="#444444")
        fig.text(.06, .035,
                 "Structured known-SOS controls: f = (sum a_i x_i²)². Exact IPM gets a supplied strict start; other solvers initialize themselves.\n"
                 "GMP receives exact affine projection; M2/CSDP uses built-in rational recovery. No Artin multiplier search or general solver ranking.",
                 fontsize=9, color="#444444")
        fig.subplots_adjust(left=.075, right=.98, top=.87, bottom=.16, hspace=.66, wspace=.36)
        stem = path.with_name(f"{path.stem}-k{exponent}")
        for extension in ("png", "svg"):
            output = Path(str(stem)+"."+extension)
            fig.savefig(output, dpi=180, facecolor="white")
            outputs.append(output)
        plt.close(fig)
    for output in outputs:
        print(f"Wrote {output}")
    return outputs
