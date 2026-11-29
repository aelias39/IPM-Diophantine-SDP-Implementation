"""Recheck saved comparison artifacts and generate tables and a GMP chart.

This reads actual results only. Failed attempts remain in the success counts;
their elapsed time is never presented as time to a certified answer.
"""

import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
from statistics import median
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "src"), str(ROOT / "benchmarks")]


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    directory = args.directory.resolve()
    manifest = read(directory / "manifest.json")
    if "finished_utc" not in manifest or any(j.get("returncode") != 0 for j in manifest["jobs"]):
        raise ValueError("The experiment has not finished successfully")
    for name, digest in manifest["source_sha256"].items():
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Measured source changed: {name}")

    from benchmarks.nvar_cases import quartic_case
    from benchmarks.nvar_sos import audit_gram
    from benchmarks.run import cases
    from macaulay2 import parse_output
    from sdp_ipm.exact import matrix, rational
    from sdp_ipm.serialization import check_certificate_file
    from sdp_ipm.sos import large_coefficient_case, rotated_large_coefficient_case

    validation = {"platform": sys.platform, "measured_source_hashes_match": True, "gram_candidates_rechecked": 0,
                  "successful_gram_certificates": 0, "primal_dual_certificates_rechecked": 0,
                  "m2_transcripts_reparsed": 0,
                  "analysis_script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    lines = ["# Post-optimization comparison tables", "",
             "Measured November 29, 2026. Three trials per main case/backend; "
             "one per Macaulay2 control setting. Times below are medians of "
             "successful trials only. Consult REPORT.md for interpretation.", ""]
    summaries = {}
    for name in ("balanced", "scaled"):
        report = read(directory / (name + ".json"))
        rows = report["results"]
        for row in rows:
            path = directory / row["raw_directory"] / "candidate.json"
            if not path.exists():
                if row.get("verified_target"):
                    raise ValueError(f"Missing successful candidate: {path}")
                continue
            candidate = read(path)
            if (candidate["format"] != "nvar-sos-gram-v1" or
                    candidate["nvariables"] != row["nvariables"] or
                    candidate["scale_exponent"] != row["scale_exponent"] or
                    rational(candidate["tolerance"]) != rational(row["tolerance"])):
                raise ValueError(f"Candidate metadata mismatch: {path}")
            audit = audit_gram(quartic_case(row["nvariables"], row["scale_exponent"]),
                               matrix(candidate["Q"]), rational(row["tolerance"]))
            for field, value in audit.items():
                if row[field] != value:
                    raise ValueError(f"Audit mismatch: {path}: {field}")
            validation["gram_candidates_rechecked"] += 1
            validation["successful_gram_certificates"] += int(audit["verified_target"])
        lines += [f"## {name.capitalize()} quartics", "",
                  "End-to-end time includes Python imports, construction, backend startup, "
                  "solving, recovery, audit, and export. Inner time covers solving/recovery.", "",
                  "| Variables | Gram dimension | Workflow | Target successes | End-to-end median (s) | Inner median (s) | Outcomes |",
                  "| ---: | ---: | --- | ---: | ---: | ---: | --- |"]
        summaries[name] = []
        for n in sorted({r["nvariables"] for r in rows}):
            for solver in report["settings"]["solvers"]:
                group = [r for r in rows if r["nvariables"] == n and r["solver"] == solver]
                good = [r for r in group if r.get("verified_target")]
                stats = {"nvariables": n, "solver": solver, "attempts": len(group),
                         "successes": len(good), "statuses": dict(Counter(r["status"] for r in group))}
                for field in ("wall_seconds", "solve_and_reconstruction_seconds"):
                    values = [r[field] for r in good]
                    stats[field] = {"median": median(values), "min": min(values), "max": max(values)} if values else None
                summaries[name].append(stats)
                wall = f"{stats['wall_seconds']['median']:.3f}" if good else "--"
                inner = f"{stats['solve_and_reconstruction_seconds']['median']:.3f}" if good else "--"
                outcomes = ", ".join(f"{v} {k}" for k, v in stats["statuses"].items())
                lines.append(f"| {n} | {n*(n+1)//2} | {solver} | {len(good)}/{len(group)} | {wall} | {inner} | {outcomes} |")
        lines.append("")

    report = read(directory / "high_accuracy.json")
    rows = report["results"]
    available = cases()
    for row in rows:
        key = "certificate_file" if row["solver"] == "exact" else "projected_certificate_file"
        success = row.get("exact_certificate") if row["solver"] == "exact" else row.get("projected_exact_certificate")
        if not success:
            continue
        # Reports retain Linux absolute paths; basename + trial ID also works on Windows.
        trial = f"{row['solver'].lower()}-{row['case']}-{report['digits']}digits-{row['repetition']}"
        path = directory / "high_accuracy-raw" / trial / Path(row[key]).name
        candidate = read(path)
        problem = available[row["case"]].problem
        if (matrix(candidate["C"]) != problem.C or
                tuple(matrix(a) for a in candidate["A"]) != tuple(problem.A) or
                tuple(map(rational, candidate["b"])) != tuple(problem.b) or
                rational(candidate["tolerance"]) != rational(row["tolerance"])):
            raise ValueError(f"Certificate does not describe the claimed case: {path}")
        if not check_certificate_file(path).valid:
            raise ValueError(f"Certificate invalid: {path}")
        validation["primal_dual_certificates_rechecked"] += 1

    lines += ["## Absolute gap target 1e-35", "",
              "Exact time includes solve and its certificate check. GMP time includes native "
              "execution plus rational projection/certification. These are inner timings, "
              "not the end-to-end timings above; common imports and extra audits are excluded.", "",
              "| Case | Workflow | Certificates | Median (s) | Min--max (s) |",
              "| --- | --- | ---: | ---: | --- |"]
    summaries["high_accuracy"] = []
    for case in dict.fromkeys(r["case"] for r in rows):
        for solver in ("exact", "SDPA-GMP"):
            group = [r for r in rows if r["case"] == case and r["solver"] == solver]
            success_key = "exact_certificate" if solver == "exact" else "projected_exact_certificate"
            time_key = "seconds" if solver == "exact" else "solve_and_certify_seconds"
            values = [r[time_key] for r in group if r.get(success_key)]
            stats = {"case": case, "solver": solver, "attempts": len(group), "successes": len(values),
                     "seconds": values}
            summaries["high_accuracy"].append(stats)
            timing = f"{median(values):.4f} | {min(values):.4f}--{max(values):.4f}" if values else "-- | --"
            lines.append(f"| {case} | {solver} | {len(values)}/{len(group)} | {timing} |")

    controls = read(directory / "m2_controls.json")
    for row in controls["results"]:
        variant = row["variant"]
        exponent = row["exponent"]
        case = (rotated_large_coefficient_case if variant.startswith("rotated") else large_coefficient_case)(exponent)
        path = directory / "m2_controls-raw" / f"k{exponent}-{variant}" / "stdout.txt"
        parsed = parse_output(path.read_text(encoding="utf-8"), case,
                              gram_scale=10**(2*exponent) if "normalized" in variant else 1)
        # Process failures may contain partial output; they remain failures even
        # if a partial transcript happens to contain a mathematical candidate.
        process_failure = row["status"] in ("timeout", "interface_or_solver_error")
        for field, value in parsed.items():
            if process_failure and (field == "status" or field not in row):
                continue
            if row[field] != value:
                raise ValueError(f"M2 transcript mismatch: {path}: {field}")
        validation["m2_transcripts_reparsed"] += 1
    lines += ["", "## Macaulay2/CSDP controls", "",
              "Exact SOS success means polynomial identity and PSD, not necessarily trace optimality.", "",
              "| Scale exponent | Setting | Backend status | Exact SOS | Trace error |",
              "| ---: | --- | --- | --- | --- |"]
    for row in controls["results"]:
        lines.append(f"| {row['exponent']} | {row['variant']} | {row['status']} | {row['exact_sos']} | {row.get('trace_error', '--')} |")

    (directory / "validation.json").write_text(json.dumps(validation, indent=2) + "\n", encoding="utf-8")
    (directory / "summary.json").write_text(json.dumps(summaries, indent=2) + "\n", encoding="utf-8")
    (directory / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    with zipfile.ZipFile(directory / "source.zip", "w", zipfile.ZIP_DEFLATED) as archive:
        names = set(manifest["source_sha256"])
        names.update(("pyproject.toml", Path(__file__).relative_to(ROOT).as_posix()))
        for name in sorted(names):
            archive.write(ROOT / name, name)

    os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "tmp" / f"matplotlib-{sys.platform}"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(10, 5.8))
    cases_order = list(dict.fromkeys(r["case"] for r in rows))
    for index, (solver, color) in enumerate((("exact", "#007C91"), ("SDPA-GMP", "#B75B00"))):
        for x, case in enumerate(cases_order):
            entry = next(s for s in summaries["high_accuracy"] if s["case"] == case and s["solver"] == solver)
            values = entry["seconds"]
            if not values:
                ax.text(x+(index-.5)*.3, .01, "No certificate", rotation=90, ha="center")
                continue
            m = median(values)
            xpos = x+(index-.5)*.3
            ax.errorbar([xpos], [m], yerr=[[m-min(values)], [max(values)-m]],
                        fmt="o", color=color, markersize=8, capsize=5,
                        label=("Exact rational IPM" if solver == "exact" else "SDPA-GMP + projection/check") if x == 0 else None)
            ax.annotate(f"{m:.3f} s; {len(values)}/{entry['attempts']}", (xpos, max(values)),
                        xytext=(0, 12), textcoords="offset points", ha="center", fontsize=9)
    ax.set_xticks(range(len(cases_order)), cases_order)
    ax.set_xlim(-.45, len(cases_order)-.55)
    ax.set_yscale("log")
    ax.set_ylim(top=ax.get_ylim()[1]*2)
    ax.set_ylabel("Solve + certification time (seconds, log scale)")
    ax.set_title("Exactly certified absolute gap <= 1e-35", loc="left", fontsize=16, fontweight="bold")
    ax.grid(axis="y", alpha=.2, which="both")
    ax.legend(loc="center left", fontsize=9)
    fig.text(.08, .04, "Three sequential trials per case/backend in WSL; median with min-max bars.\n"
             "Inner timings exclude common imports and extra audits. Exact IPM receives a supplied strict start.", fontsize=9)
    fig.subplots_adjust(left=.1, right=.97, bottom=.2, top=.88)
    for extension in ("png", "svg"):
        fig.savefig(directory / ("high_accuracy." + extension), dpi=180, facecolor="white")
    plt.close(fig)
    print(json.dumps(validation, indent=2))


if __name__ == "__main__":
    main()
