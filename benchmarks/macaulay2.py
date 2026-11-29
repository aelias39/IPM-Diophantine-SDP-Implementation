"""Run actual Macaulay2 SOS workflows, retaining transcripts and exact Gram audits.

Under WSL: tmp/venv-wsl/bin/python benchmarks/macaulay2.py
Each case/backend gets a fresh M2 process. No MOSEK license is assumed.
"""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sdp_ipm.exact import inner, is_psd, rational
from sdp_ipm.sdpa import _run_process
from sdp_ipm.sos import gram_polynomial, large_coefficient_case, rotated_large_coefficient_case
import sympy as sp


def script(exponent, rotated, backend, *, trace_objective=True, normalize=False, round_tol=3):
    # All substitutions are validated finite choices/integers, not M2 code input.
    expression = ("(M*(x+y)^2-(x-y)^2)^2+((x+y)*(x-y))^2" if rotated
                  else "(M*x^2-y^2)^2+(x*y)^2")
    return f'''needsPackage "SumsOfSquares";
print("M2_VERSION\\t"|version#"VERSION");
R=QQ[x,y];
M=10^{exponent};
f={expression};
f=f/{'M^2' if normalize else '1'};
print f;
z=transpose matrix {{{{x^2,x*y,y^2}}}};
sol=solveSOS(f,z,Solver=>"{backend}",TraceObj=>{'true' if trace_objective else 'false'},RoundTol=>{round_tol},Verbosity=>3);
print("STATUS\\t"|toString status sol);
Q=sol#GramMatrix;
if Q===null then print "NO_GRAM" else (
    exactRing := ring Q === QQ;
    print("RATIONAL_GRAM\\t"|toString exactRing);
    if exactRing then print("GRAM\\t"|toString apply(flatten entries Q,toString));
    s := try sosPoly sol else null;
    if s===null then print "NO_SOS" else (
        good := coefficientRing(ring s)===QQ and value(s)==f and all(coefficients s,c->c>=0);
        print("M2_EXACT_SOS\\t"|toString good);
    );
);
'''


def parse_output(text, case, *, gram_scale=1):
    # M2 expands tabs to aligned spaces on output.
    markers = r"^(M2_VERSION|STATUS|RATIONAL_GRAM|GRAM|M2_EXACT_SOS)\s+(.+)$"
    fields = dict(re.findall(markers, text, re.MULTILINE))
    row = {"status": fields.get("STATUS", "no_status"),
           "macaulay2_version": fields.get("M2_VERSION"),
           "m2_exact_sos": fields.get("M2_EXACT_SOS") == "true",
           "exact_sos": False}
    if "GRAM" in fields:
        tokens = fields["GRAM"].strip().removeprefix("{").removesuffix("}").split(",")
        if len(tokens) != 9:
            raise ValueError("Expected a 3x3 Gram matrix")
        Q = rational(gram_scale)*sp.ImmutableMatrix(3, 3, [rational(t.strip()) for t in tokens])
        identity = gram_polynomial(Q, case.monomials) == case.polynomial
        psd = is_psd(Q)
        row.update(gram=[[str(Q[i,j]) for j in range(3)] for i in range(3)],
                   exact_polynomial_identity=identity, exact_psd=psd,
                   exact_sos=bool(identity and psd),
                   trace_error=str(inner(case.problem.C, Q)-case.optimum))
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m2", default=shutil.which("M2"))
    parser.add_argument("--backends", nargs="+", choices=["CSDP", "SDPA", "M2", "MOSEK"], default=["CSDP"])
    parser.add_argument("--exponents", nargs="+", type=int, default=[0,6,12,20])
    parser.add_argument("--families", nargs="+", choices=["original", "rotated"], default=["original", "rotated"])
    parser.add_argument("--feasibility-only", action="store_true", help="Do not minimize Gram trace")
    parser.add_argument("--normalize", action="store_true", help="Divide polynomial by M^2 before solving; undo for audit")
    parser.add_argument("--round-tol", type=int, default=3, help="Macaulay2 rational reconstruction starting precision")
    parser.add_argument("--timeout", type=float, default=120)
    parser.add_argument("--output", type=Path, default=Path("benchmarks/scratch/macaulay2_results.json"))
    args = parser.parse_args()
    if not args.m2 or any(k < 0 for k in args.exponents):
        parser.error("Install/configure M2 and supply nonnegative exponents")
    if not 1 <= args.round_tol < 32:
        parser.error("round-tol must be between 1 and 31 for this reconstruction experiment")
    report = {"platform": platform.platform(), "settings": {"TraceObj": not args.feasibility_only, "RoundTol": args.round_tol,
                                                           "normalize_by_M_squared": args.normalize},
              "protocol": "Fresh M2 process; full SOS workflow including reconstruction. Python independently audits rational Gram matrices. Seconds include M2 startup; not comparable to solve-only timings.",
              "results": []}
    for name in ("M2", "csdp", "sdpa"):
        exe = shutil.which(name)
        if exe:
            report[name + "_sha256"] = hashlib.sha256(Path(exe).read_bytes()).hexdigest()
    for backend in args.backends:
        for family in args.families:
            rotated = family == "rotated"
            for exponent in args.exponents:
                case = (rotated_large_coefficient_case if rotated else large_coefficient_case)(exponent)
                directory = args.output.parent / (args.output.stem + "-raw") / (backend.lower()+"-"+case.name)
                directory.mkdir(parents=True, exist_ok=True)
                input_path = directory / "case.m2"
                input_path.write_text(script(exponent, rotated, backend, trace_objective=not args.feasibility_only,
                                             normalize=args.normalize, round_tol=args.round_tol), encoding="utf-8")
                row = {"case": case.name, "backend": backend, "transcript": str(directory / "stdout.txt")}
                started = perf_counter()
                try:
                    process = _run_process([args.m2, "--script", str(input_path.resolve())], timeout=args.timeout)
                    row.update(seconds=perf_counter()-started, returncode=process.returncode)
                    (directory / "stdout.txt").write_text(process.stdout, encoding="utf-8")
                    (directory / "stderr.txt").write_text(process.stderr, encoding="utf-8")
                    row.update(parse_output(process.stdout, case,
                                            gram_scale=10**(2*exponent) if args.normalize else 1))
                    if process.returncode:
                        row["status"] = "interface_or_solver_error"
                except subprocess.TimeoutExpired as exc:
                    row["status"] = "timeout"
                    (directory / "stdout.txt").write_text(exc.stdout or "", encoding="utf-8")
                    (directory / "stderr.txt").write_text(exc.stderr or "", encoding="utf-8")
                report["results"].append(row)
                args.output.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
                print(case.name, backend, row["status"], "exact SOS:", row.get("exact_sos"), flush=True)


if __name__ == "__main__":
    main()
