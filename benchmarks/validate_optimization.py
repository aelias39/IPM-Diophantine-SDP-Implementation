"""Recheck final artifacts with the unoptimized certificate checker and old audit.

Example (project directory):
python benchmarks/validate_optimization.py --reference-source tmp/optimization_reference
"""

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "benchmarks/diagnostics/optimization_2026-11-26"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-source", type=Path, required=True)
    parser.add_argument("--after", type=Path, default=FOLDER / "after_final")
    parser.add_argument("--prior-audit", type=Path, default=ROOT / "benchmarks/diagnostics/profiling_2026-11-24")
    parser.add_argument("--output", type=Path, default=FOLDER / "validation.json")
    parser.add_argument("--skip-missing-audits", action="store_true",
                        help="Recheck certificates for larger cases without a saved iteration audit")
    args = parser.parse_args()
    from artifact_sources import verify_sources
    reference = args.reference_source.resolve()
    sys.path.insert(0, str(reference / "src"))
    from sdp_ipm import serialization
    require(Path(serialization.__file__).resolve().is_relative_to(reference),
            "Certificate checker must be imported from the reference source")
    counts = dict(cases=0, certificates_rechecked_by_original_code=0,
                  identical_audit_records=0, identical_matrix_snapshots=0)
    for folder in sorted(args.after.glob("*-rounded")):
        summary = json.loads((folder / "summary.json").read_text())
        require(all(p["status"] == "certified" for p in summary["passes"]), "Uncertified pass")
        # Historical runs have an immutable source archive; user-supplied new
        # runs must still match the live source unless they carry such an archive.
        source_archive = args.after.parent / "after_source.zip"
        if source_archive.exists():
            source_check = verify_sources(ROOT, summary["source_sha256"], source_archive)
            counts.setdefault("working_source_differences", []).extend(source_check["working_source_differences"])
            counts["archived_source_hashes_match"] = True
        else:
            for name, digest in summary["source_sha256"].items():
                actual = hashlib.sha256((ROOT / name.replace("\\", "/")).read_bytes()).hexdigest()
                require(actual == digest, f"Working source changed since measurement: {name}")
        for certificate in folder.glob("certificate-*.json"):
            require(serialization.check_certificate_file(certificate).valid,
                    f"Original checker rejected {certificate}")
            counts["certificates_rechecked_by_original_code"] += 1
        prior = args.prior_audit / folder.name
        counts["cases"] += 1
        if args.skip_missing_audits and not (folder / "iterations.jsonl").exists():
            counts.setdefault("cases_without_iteration_audit", []).append(folder.name)
            continue
        old = [json.loads(line) for line in (prior / "iterations.jsonl").read_text().splitlines()]
        new = [json.loads(line) for line in (folder / "iterations.jsonl").read_text().splitlines()]
        strip_timing = lambda row: {k: v for k, v in row.items() if not k.endswith("_seconds_in_audit")}
        require([strip_timing(r) for r in old] == [strip_timing(r) for r in new],
                f"Audit metrics changed in {folder.name}")
        old_matrices = json.loads((prior / "matrices.json").read_text())
        new_matrices = json.loads((folder / "matrices.json").read_text())
        require(old_matrices == new_matrices, f"Exact matrix snapshots changed in {folder.name}")
        counts["identical_audit_records"] += len(new)
        counts["identical_matrix_snapshots"] += len(new_matrices)
    require(counts["cases"] > 0, "No cases found")
    counts["working_source_differences"] = sorted(set(counts.get("working_source_differences", [])))
    counts["working_source_hashes_match"] = not counts["working_source_differences"]
    counts["reference_checker_sha256"] = {
        name: hashlib.sha256((reference / "src/sdp_ipm" / name).read_bytes()).hexdigest()
        for name in ("exact.py", "certificate.py", "serialization.py")}
    args.output.write_text(json.dumps(counts, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    main()
