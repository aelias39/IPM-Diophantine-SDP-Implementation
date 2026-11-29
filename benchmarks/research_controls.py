"""Fair Macaulay2/CSDP controls: objectives, scaling, reconstruction, basis change.

Run in WSL with tmp/venv-wsl/bin/python benchmarks/research_controls.py
No expected outcome is hard-coded; successes are audited as carefully as failures.
"""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess
from time import perf_counter

from macaulay2 import script, parse_output
from sdp_ipm.sos import large_coefficient_case, rotated_large_coefficient_case
from sdp_ipm.sdpa import _run_process


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exponents", type=int, nargs="+", default=[0, 2, 4, 6, 8, 12, 20])
    parser.add_argument("--output", type=Path, default=Path("benchmarks/scratch/research_controls.json"))
    parser.add_argument("--timeout", type=float, default=90)
    args = parser.parse_args()
    if any(k < 0 for k in args.exponents):
        parser.error("exponents must be nonnegative")
    m2 = shutil.which("M2")
    if not m2:
        parser.error("M2 not found; run this script inside Ubuntu WSL")
    # Undoing the rotation is a positive control, not a new polynomial claim.
    variants = [(f"{'rotated' if rot else 'original'}-{'trace' if trace else 'feas'}-"
                 f"{'normalized' if norm else 'raw'}-round{rnd}", rot, trace, norm, rnd)
                for rot, trace, norm, rnd in
                [(True, True, False, 3), (True, False, False, 3),
                 (True, True, True, 3), (True, False, True, 3),
                 (True, True, False, 20), (True, False, True, 20),
                 (False, True, False, 3), (False, False, False, 3)]]
    report = {"platform": platform.platform(), "backend": "CSDP", "variants": variants, "results": [],
              "protocol": "Fresh M2 process. Same standard Gram basis. Exact QQ Gram audits undo scalar normalization. Original family controls undo the variable transformation. Feasibility-only calls do not promise trace optimality."}
    for name in ("M2", "csdp"):
        report[name+"_sha256"] = hashlib.sha256(Path(shutil.which(name)).read_bytes()).hexdigest()
    for k in args.exponents:
        for label, rotated, trace, normalized, rounding in variants:
            case = (rotated_large_coefficient_case if rotated else large_coefficient_case)(k)
            directory = args.output.parent / (args.output.stem+"-raw") / f"k{k}-{label}"
            directory.mkdir(parents=True, exist_ok=True)
            path = directory / "case.m2"
            path.write_text(script(k, rotated, "CSDP", trace_objective=trace, normalize=normalized,
                                   round_tol=rounding), encoding="utf-8")
            row = {"exponent": k, "variant": label, "case": case.name, "transcript": str(directory/"stdout.txt")}
            started = perf_counter()
            try:
                proc = _run_process([m2, "--script", str(path.resolve())], timeout=args.timeout)
                row.update(seconds=perf_counter()-started, returncode=proc.returncode)
                (directory/"stdout.txt").write_text(proc.stdout, encoding="utf-8")
                (directory/"stderr.txt").write_text(proc.stderr, encoding="utf-8")
                row.update(parse_output(proc.stdout, case, gram_scale=10**(2*k) if normalized else 1))
                if proc.returncode:
                    row["status"] = "interface_or_solver_error"
            except subprocess.TimeoutExpired as exc:
                row.update(status="timeout", exact_sos=False)
                (directory/"stdout.txt").write_text(exc.stdout or "", encoding="utf-8")
                (directory/"stderr.txt").write_text(exc.stderr or "", encoding="utf-8")
            report["results"].append(row)
            args.output.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
            print(k, label, row["status"], "exact SOS:", row.get("exact_sos"), flush=True)


if __name__ == "__main__":
    main()
