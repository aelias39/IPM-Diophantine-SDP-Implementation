"""Measure the bit-growth effect of disabling iterate rounding, with a hard step cap.

This compares two variants of OUR implementation. It is not an SDPA-GMP comparison.
"""

import json
from pathlib import Path
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sdp_ipm import SolverOptions, solve, SolverError
from sdp_ipm.instances import suite


def main():
    report = []
    for rounding in (True, False):
        rows = []
        def record(info, _):
            rows.append({"iteration": info.iteration, "before": info.bits_before_rounding,
                         "after": info.bits_after_rounding})
        started = perf_counter()
        status = "completed"
        try:
            solve(suite()[1].problem, "1e-50", callback=record,
                  options=SolverOptions(rounding=rounding, max_iterations=6, max_entry_bits=20000,
                                        max_seconds=60))
        except SolverError as exc:
            status = type(exc).__name__
        report.append({"rounding": rounding, "seconds": perf_counter()-started,
                       "status": status, "completed_iterations": rows})
    destination = Path(__file__).resolve().parent / "ablation.json"
    destination.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
