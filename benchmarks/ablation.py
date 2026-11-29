"""Measure the bit-growth effect of disabling iterate rounding, with a hard step cap.

This compares two variants of OUR implementation. It is not an SDPA-GMP comparison.
"""

import argparse
import hashlib
import json
from pathlib import Path
import platform
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sdp_ipm import SolverOptions, solve, SolverError
from sdp_ipm.instances import suite
from sdp_ipm.serialization import write_certificate
from sdp_ipm.sos import rotated_large_coefficient_case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--complete", action="store_true", help="Allow convergence, rather than cap at six iterations")
    parser.add_argument("--cases", nargs="+", choices=["sqrt2", "rotated_sos_6"], default=["sqrt2"])
    parser.add_argument("--digits", type=int, default=50)
    parser.add_argument("--output", type=Path, default=Path("benchmarks/scratch/ablation.json"))
    args = parser.parse_args()
    if args.digits < 1:
        parser.error("digits must be positive")
    problems = {"sqrt2": suite()[1].problem,
                "rotated_sos_6": rotated_large_coefficient_case(6).problem}
    report = []
    for name in args.cases:
        for rounding in (True, False):
            rows = []
            def record(info, _):
                rows.append({"iteration": info.iteration, "phase": info.phase,
                             "before": info.bits_before_rounding, "after": info.bits_after_rounding})
            tolerance = f"1e-{args.digits}"
            options = SolverOptions(rounding=rounding, max_iterations=20000 if args.complete else 6,
                                    max_entry_bits=20000, max_seconds=60)
            row = {"case": name, "rounding": rounding, "tolerance": tolerance,
                   "options": vars(options), "exact_certificate": False}
            started = perf_counter()
            try:
                result = solve(problems[name], tolerance, callback=record, options=options)
                row.update(status="certified", exact_certificate=result.certificate.valid,
                           gap=str(result.gap), max_stored_iterate_bits=result.max_stored_iterate_bits,
                           peak_observed_matrix_bits=result.peak_observed_matrix_bits)
                path = args.output.parent/(args.output.stem+"-raw")/f"{name}-{rounding}"/"certificate.json"
                write_certificate(path, problems[name], result.X, result.y, tolerance)
                row["certificate_file"] = str(path)
            except SolverError as exc:
                row.update(status=type(exc).__name__, reason=str(exc))
            row.update(seconds=perf_counter()-started, completed_iterations=rows,
                       max_completed_iterate_bits=max((r["after"] for r in rows), default=0))
            report.append(row)
            print(name, "rounding:", rounding, row["status"], "steps:", len(rows), flush=True)
    metadata = {"platform": platform.platform(), "python": sys.version,
                "protocol": "Same start, tolerance and resource guards within each pair; only iterate rounding changes. Parameter compression stays enabled. Time limits are cooperative. This is not a GMP comparison.",
                "source_sha256": {str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                                  for p in [Path(__file__), Path(__file__).resolve().parents[1]/"src/sdp_ipm/solver.py"]},
                "results": report}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
