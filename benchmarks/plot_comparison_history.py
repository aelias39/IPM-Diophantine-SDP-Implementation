"""Regenerate figures for the retained October comparisons; never rerun solvers."""

import json
import os
import sys
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "tmp" / f"matplotlib-{sys.platform}"))


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))["results"]


def save(fig, folder, name):
    import matplotlib.pyplot as plt
    for extension in ("png", "svg"):
        fig.savefig(folder / f"{name}.{extension}", dpi=180, facecolor="white")
    plt.close(fig)


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap

    folder = ROOT / "benchmarks/comparisons/2026-10-12-sos"
    rows = read(folder / "gmp_comparison.json")
    cases = list(dict.fromkeys(r["case"] for r in rows))
    fig, ax = plt.subplots(figsize=(10, 5.8))
    for offset, solver, color, label in (
        (-.13, "exact", "#007c91", "Exact rational IPM"),
        (.13, "SDPA-GMP", "#b75b00", "SDPA-GMP + exact projection/check"),
    ):
        for index, case in enumerate(cases):
            group = [r for r in rows if r["solver"] == solver and r["case"] == case]
            key = "exact_certificate" if solver == "exact" else "projected_exact_certificate"
            timing = "seconds" if solver == "exact" else "solve_and_certify_seconds"
            values = [r[timing] for r in group if r.get(key)]
            if not values:
                continue
            m = median(values)
            ax.errorbar(index + offset, m, yerr=[[m-min(values)], [max(values)-m]],
                        fmt="o", capsize=5, color=color, label=label if index == 0 else None)
            ax.annotate(f"{m:.3f} s; {len(values)}/{len(group)}", (index + offset, max(values)),
                        xytext=(0, 10), textcoords="offset points", ha="center", fontsize=9)
    ax.set(xticks=range(len(cases)), xticklabels=cases, yscale="log",
           ylabel="Solve + certification time (seconds, log scale)")
    ax.set_ylim(top=ax.get_ylim()[1]*2)
    ax.set_title("October 12: exactly certified gap <= 1e-35", loc="left", fontsize=16)
    ax.legend(loc="center left", fontsize=9)
    ax.grid(axis="y", alpha=.2, which="both")
    fig.text(.09, .04, "Three trials per workflow/case; median and observed min-max. WSL, pre-optimization code.\n"
             "Inner timings exclude imports and extra audits. Exact IPM receives a supplied strict start.", fontsize=9)
    fig.subplots_adjust(left=.11, right=.96, bottom=.2, top=.88)
    save(fig, folder, "gmp_comparison")

    exact = read(folder / "rotated_exact.json")
    m2 = read(folder / "macaulay2_results.json")
    cases = ["rotated_sos_6", "rotated_sos_12"]
    values = [[int(next(r for r in exact if r["case"] == case)["exact_certificate"]),
               int(next(r for r in m2 if r["case"] == case and r["backend"] == "CSDP")["exact_sos"])]
              for case in cases]
    fig, ax = plt.subplots(figsize=(9, 4.6))
    ax.imshow(values, cmap=ListedColormap(["#f3d1c8", "#b8dfd1"]), vmin=0, vmax=1, aspect="auto")
    for y, row in enumerate(values):
        for x, value in enumerate(row):
            ax.text(x, y, "Exact certificate" if value else "No exact SOS returned", ha="center", va="center")
    ax.set(xticks=[0, 1], xticklabels=["Exact rational IPM", "Macaulay2 / CSDP"],
           yticks=[0, 1], yticklabels=cases)
    ax.set_title("October SOS study: certificates in the rotated basis", loc="left", pad=16)
    fig.text(.08, .04, "One trial per cell. Exact IPM also certifies gap <= 1e-20 and receives a supplied strict start.\n"
             "M2: trace objective, raw coefficients, default recovery. Undoing the variable change rescues M2.\n"
             "This compares certificate outcomes, not matched-accuracy runtimes or SOS discovery from scratch.", fontsize=9)
    fig.subplots_adjust(left=.19, right=.96, bottom=.28, top=.84)
    save(fig, folder, "macaulay2_comparison")

    folder = ROOT / "benchmarks/comparisons/2026-10-09-floating-point"
    rows = read(folder / "results.json")
    cases = list(dict.fromkeys(r["case"] for r in rows))
    solvers = ["exact", "CLARABEL", "SCS", "SDPA"]
    # Use the common numerical target audit; exact certification is stronger.
    values = [[int(next(r for r in rows if r["case"] == case and r["solver"] == solver)
                   .get("meets_numerical_target", False)) for solver in solvers] for case in cases]
    fig, ax = plt.subplots(figsize=(10, 5.5))
    ax.imshow(values, cmap=ListedColormap(["#f3d1c8", "#b8dfd1"]), vmin=0, vmax=1, aspect="auto")
    for y, row in enumerate(values):
        for x, value in enumerate(row):
            label = "Exact certificate" if x == 0 and value else ("Pass" if value else "Target not met")
            ax.text(x, y, label, ha="center", va="center", fontsize=10)
    ax.set(xticks=range(len(solvers)), xticklabels=["Exact IPM", "Clarabel", "SCS", "SDPA 7.3.9"],
           yticks=range(len(cases)), yticklabels=cases)
    ax.set_title("October 9: original-data audit at absolute target 1e-35", loc="left", pad=16)
    fig.text(.08, .04, "Single Windows trials; accuracy demonstration, not a runtime ranking. GMP was unavailable.\n"
             "The 1e-6 positive controls are retained separately. Exact IPM receives a supplied strict start.\n"
             "Failure at 1e-35 does not imply violation of a solver's relative stopping rules.", fontsize=9)
    fig.subplots_adjust(left=.16, right=.97, bottom=.24, top=.85)
    save(fig, folder, "accuracy_comparison")


if __name__ == "__main__":
    main()
