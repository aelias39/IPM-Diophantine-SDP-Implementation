"""Sequential, source-archived before/after study of exact matrix optimizations.

The reference source must be captured before editing the solver. This runner
uses the same audit driver and Python executable for all three variants, with
explicit GMP or FLINT selection. No solver comparison timings are reused.
"""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[1]
CASES = ["sqrt2", "offcenter_trace", "dense_0", "rotated_sos_6", "quartic_n3_k0"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--flint-path", type=Path, required=True,
                        help="Directory containing the isolated python-flint installation")
    args = parser.parse_args()
    output, reference, flint_path = (p.resolve() for p in (args.output, args.reference_source, args.flint_path))
    output.mkdir(parents=True, exist_ok=True)
    if any((output / n).exists() for n in ("before_gmp", "after_gmp", "after_flint")):
        parser.error("Choose fresh study directories; earlier timings are never overwritten")
    previous_manifest = json.loads((output / "manifest.json").read_text()) if (output / "manifest.json").exists() else {}
    # Instrumentation compatibility is independent of the reference optimizer.
    shutil.copyfile(ROOT / "benchmarks/profile_solver.py", reference / "benchmarks/profile_solver.py")
    for base, name in ((reference, "before_source.zip"), (ROOT, "after_source.zip")):
        with zipfile.ZipFile(output / name, "w", zipfile.ZIP_DEFLATED) as archive:
            for p in sorted([*base.glob("src/sdp_ipm/*.py"), *base.glob("benchmarks/*.py"), base / "pyproject.toml"]):
                archive.write(p, p.relative_to(base))
    manifest = {"started_utc": datetime.now(timezone.utc).isoformat(), "python": sys.executable,
                "baseline_revision": previous_manifest.get("baseline_revision"),
                "reference_source": str(reference), "flint_path": str(flint_path),
                "protocol": "Sequential fresh worker per case; 3 unprofiled baselines, separate profile/audit. "
                            "Same target 1e-6, caps, interpreter and audit driver. Core five cases have full "
                            "iteration audits; n=5 quartic has baseline/profile and final certificate checks only. "
                            "FLINT is a separate backend experiment. No external solver timings are measured.",
                "archives_sha256": {n: hashlib.sha256((output / n).read_bytes()).hexdigest()
                                    for n in ("before_source.zip", "after_source.zip")}, "jobs": []}

    def save():
        (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    def execute(name, command, env):
        job = {"name": name, "command": command, "started_utc": datetime.now(timezone.utc).isoformat(),
               "PYTHONPATH": env["PYTHONPATH"], "SYMPY_GROUND_TYPES": env["SYMPY_GROUND_TYPES"]}
        manifest["jobs"].append(job)
        save()
        with (output / f"{name}.log").open("w", encoding="utf-8") as log:
            with subprocess.Popen(command, cwd=ROOT, env=env, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, text=True, encoding="utf-8") as process:
                for line in process.stdout:
                    log.write(line)
                    log.flush()
                    print(line, end="", flush=True)
                job["returncode"] = process.wait()
        job["finished_utc"] = datetime.now(timezone.utc).isoformat()
        save()
        if job["returncode"]:
            raise SystemExit(f"{name} failed; see its preserved log")

    common = ["--digits", "6", "--repeats", "3", "--max-seconds", "600"]
    for variant, base, backend in (("before_gmp", reference, "gmpy"),
                                    ("after_gmp", ROOT, "gmpy"), ("after_flint", ROOT, "flint")):
        env = os.environ.copy()
        env["PYTHONPATH"] = os.pathsep.join([str(base / "src"), str(flint_path)])
        env["SYMPY_GROUND_TYPES"] = backend
        env["PYTHONIOENCODING"] = "utf-8"
        env["MPLCONFIGDIR"] = str(ROOT / "tmp" / f"matplotlib-{sys.platform}")
        probe = [sys.executable, "-c", "import json,sys,sympy,flint,gmpy2; from sympy.external.gmpy import GROUND_TYPES; "
                 "print(json.dumps(dict(python=sys.version,sympy=sympy.__version__,flint=flint.__version__,"
                 "gmpy2=gmpy2.__version__,ground_types=GROUND_TYPES)))"]
        environment = json.loads(subprocess.check_output(probe, env=env, text=True))
        if environment["ground_types"] != backend:
            raise RuntimeError("Requested arithmetic backend was not selected")
        manifest.setdefault("environments", {})[variant] = environment
        stages = ["baseline"] if variant == "before_gmp" else ["baseline", "profile", "audit"]
        for case in CASES + ["quartic_n5_k0"]:
            selected = [s for s in stages if not (case == "quartic_n5_k0" and s == "audit")]
            command = [sys.executable, "-u", str(base / "benchmarks/profile_solver.py"), "--cases", case,
                       *common, "--stages", *selected, "--output", str(output / variant)]
            execute(f"{variant}-{case}", command, env)

    env["PYTHONPATH"] = str(ROOT / "src")
    env["SYMPY_GROUND_TYPES"] = "gmpy"
    for before, after, folder, extra in (
        ("before_gmp", "after_gmp", "code_comparison", []),
        ("after_gmp", "after_flint", "backend_comparison", ["--allow-backend-change"]),
        ("before_gmp", "after_flint", "combined_comparison", ["--allow-backend-change"]),
    ):
        execute(folder, [sys.executable, "benchmarks/compare_profiles.py", "--before", str(output / before),
                         "--after", str(output / after), "--output", str(output / folder),
                         "--before-label", before.replace("_", " "), "--after-label", after.replace("_", " "),
                         *extra], env)
    for variant in ("after_gmp", "after_flint"):
        execute(f"validate-{variant}", [sys.executable, "benchmarks/validate_optimization.py",
                "--reference-source", str(reference), "--after", str(output / variant),
                "--prior-audit", str(ROOT / "benchmarks/diagnostics/optimization_2026-11-26/after_final"),
                "--skip-missing-audits", "--output", str(output / f"validation-{variant}.json")], env)
    manifest["finished_utc"] = datetime.now(timezone.utc).isoformat()
    save()


if __name__ == "__main__":
    main()
