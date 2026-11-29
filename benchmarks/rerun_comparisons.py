"""Replay the post-optimization comparisons sequentially inside Ubuntu WSL.

Run from the repository root with the existing WSL Python environment. Every
experiment uses the existing benchmark harness; this file only records commands
and transcripts and prevents accidentally overwriting an earlier experiment.
"""

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--mirror-output", type=Path,
                        help="Copy completed experiments to durable storage between timed stages")
    parser.add_argument("--ground-types", choices=("gmpy", "flint", "python"),
                        help="Explicit SymPy arithmetic backend for all Python workers")
    args = parser.parse_args()
    if args.ground_types:
        os.environ["SYMPY_GROUND_TYPES"] = args.ground_types
    from sympy.external.gmpy import GROUND_TYPES
    if args.ground_types and GROUND_TYPES != args.ground_types:
        parser.error(f"Requested {args.ground_types}, but SymPy selected {GROUND_TYPES}")
    output = args.output.resolve()
    mirror = args.mirror_output.resolve() if args.mirror_output else None
    if mirror and (mirror == output or mirror.exists()):
        parser.error("Mirror must be a fresh directory distinct from the output directory")
    output.mkdir(parents=True, exist_ok=True)
    manifest_path = output / "manifest.json"
    if manifest_path.exists() or any(output.glob("*-raw")):
        parser.error("Choose a fresh output directory to preserve earlier results.")

    jobs = [
        ("balanced", ["benchmarks/nvar_sos.py", "--variables", "2", "3", "4", "5",
                      "--digits", "6", "--repeats", "3", "--timeout", "60"]),
        ("scaled", ["benchmarks/nvar_sos.py", "--variables", "2", "3", "4",
                    "--scale-exponents", "6", "--digits", "6", "--repeats", "3",
                    "--timeout", "60", "--sdpa-lambda", "1e15"]),
        ("high_accuracy", ["benchmarks/run.py", "--digits", "35", "--repeats", "3",
                           "--timeout", "300", "--sdpa-settings-digits", "65",
                           "--sdpa-lambda", "1e25", "--solvers", "exact", "SDPA-GMP",
                           "--sdpa-gmp", "tmp/sdpa-gmp/sdpa_gmp", "--cases",
                           "sqrt2", "sos_12", "rotated_sos_6"]),
        ("m2_controls", ["benchmarks/research_controls.py", "--exponents", "0", "6", "12",
                         "--timeout", "90"]),
    ]
    sources = list((ROOT / "src/sdp_ipm").glob("*.py")) + list((ROOT / "benchmarks").glob("*.py"))
    sources.append(Path(__file__).resolve())
    manifest = {
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "platform": platform.platform(), "python": sys.version,
        "arithmetic_backend": GROUND_TYPES,
        "versions": {},
        "output_directory": str(output), "working_directory": str(ROOT),
        "mirror_directory": str(mirror) if mirror else None,
        "protocol": "Sequential fresh-process trials; no profilers or concurrent test suite. "
                    "Existing harness settings preserved; three repeats for each main comparison, "
                    "one trial per Macaulay2 control setting. See each report for timing boundaries.",
        "source_sha256": {p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                          for p in sorted(sources)},
        "jobs": [],
    }
    for package in ("sympy", "gmpy2", "python-flint", "psutil", "numpy", "matplotlib"):
        try:
            manifest["versions"][package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            manifest["versions"][package] = None

    def save():
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    def checkpoint():
        # These copies happen between experiment groups, outside timed trials.
        # Keeping durable checkpoints avoids relying on temporary-file lifetime.
        if mirror:
            shutil.copytree(output, mirror, dirs_exist_ok=True)
            print(f"Saved durable checkpoint: {mirror}", flush=True)

    save()
    # Preserve the measured source before running. Later analysis never rewrites
    # this archive with a newer working tree or silently changes its provenance.
    with zipfile.ZipFile(output / "source.zip", "w", zipfile.ZIP_DEFLATED) as archive:
        for name in sorted(set(manifest["source_sha256"]) | {"pyproject.toml"}):
            archive.write(ROOT / name, name)
    for name, arguments in jobs:
        command = [sys.executable, "-u", *arguments, "--output", str(output / (name + ".json"))]
        job = {"name": name, "command": command, "started_utc": datetime.now(timezone.utc).isoformat()}
        manifest["jobs"].append(job)
        save()
        print(f"Starting {name}", flush=True)
        with (output / (name + ".log")).open("w", encoding="utf-8") as log:
            with subprocess.Popen(command, cwd=ROOT, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, text=True) as process:
                for line in process.stdout:
                    log.write(line)
                    log.flush()
                    print(line, end="", flush=True)
                job["returncode"] = process.wait()
        job["finished_utc"] = datetime.now(timezone.utc).isoformat()
        save()
        checkpoint()
        if job["returncode"]:
            raise SystemExit(f"{name} failed; inspect the preserved log before continuing.")
    manifest["finished_utc"] = datetime.now(timezone.utc).isoformat()
    save()
    checkpoint()
    # Validate before this WSL invocation exits, and mirror even if analysis
    # fails so a reporting problem never requires repeating the timed solves.
    command = [sys.executable, str(Path(__file__).with_name("summarize_comparisons.py")), str(output)]
    with (output / "validation.log").open("w", encoding="utf-8") as log:
        result = subprocess.run(command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
    manifest["validation_returncode"] = result.returncode
    save()
    checkpoint()
    print((output / "validation.log").read_text(encoding="utf-8"), flush=True)
    if result.returncode:
        raise SystemExit("Saved-artifact validation failed; raw results remain checkpointed.")


if __name__ == "__main__":
    main()
