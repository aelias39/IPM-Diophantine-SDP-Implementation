"""Benchmark growing n-variable quartic SOS problems and plot audited results.

Run all three solvers inside WSL for a same-platform comparison. See README.
The primary timing is fresh-process wall time INCLUDING construction, startup,
reconstruction, exact audit and certificate export, for every backend.
"""

import argparse
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "src")]
SOLVERS = ("exact", "SDPA-GMP", "M2-CSDP")


def save_json(path, data):
    """Replace the report atomically after every trial, preserving partial runs."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def project_gram(problem, X):
    """Project onto exact coefficient equalities, without using the optimum.

    For a monomial Gram basis, distinct coefficient matrices have disjoint
    supports and are Frobenius-orthogonal. Projection does NOT guarantee PSD.
    """
    from sdp_ipm.exact import inner
    projected = X.copy().as_mutable()
    for A, b in zip(problem.A, problem.b):
        norm2 = inner(A, A)
        if not norm2:
            if b:
                raise ValueError("Inconsistent zero coefficient constraint")
            continue
        projected -= (inner(A, projected)-b)/norm2*A
    return projected.as_immutable()


def audit_gram(case, Q, tolerance):
    """A success requires exact identity AND PSD AND the common absolute target.

    The independently proved trace lower bound is used for ALL three solvers.
    A merely feasible SOS certificate is separately reported and is never
    counted as a successful trace optimization.
    """
    import sympy as sp
    from sdp_ipm.exact import inner, is_psd
    from sdp_ipm.sos import gram_polynomial
    if Q.shape != case.problem.C.shape:
        raise ValueError("Gram matrix size mismatch")
    identity = gram_polynomial(Q, case.monomials) == case.polynomial
    symmetric = Q == Q.T
    psd = symmetric and is_psd(Q)
    gap = inner(case.problem.C, Q) - case.optimum
    sos = bool(identity and psd)
    return {"exact_identity": bool(identity), "exact_psd": bool(psd), "exact_sos": sos,
            "objective_gap": str(gap), "objective_gap_approx": str(sp.N(gap, 10)),
            "verified_target": bool(sos and 0 <= gap <= tolerance)}


def macaulay_script(case, round_tol):
    """Explicit monomials ensure M2 receives the SAME Gram representation."""
    variables = ",".join(map(str, case.variables))
    polynomial = str(case.polynomial).replace("**", "^")
    monomials = ",".join(str(z).replace("**", "^") for z in case.monomials)
    return f'''needsPackage "SumsOfSquares";
print("M2_VERSION\\t"|version#"VERSION");
R=QQ[{variables}];
f={polynomial};
z=transpose matrix {{{{{monomials}}}}};
sol=solveSOS(f,z,Solver=>"CSDP",TraceObj=>true,RoundTol=>{round_tol},Verbosity=>1);
print("STATUS\\t"|toString status sol);
Q=sol#GramMatrix;
if Q===null then print "NO_GRAM" else (
    print("RATIONAL_GRAM\\t"|toString(ring Q===QQ));
    if ring Q===QQ then (
        scan(numRows Q,i->scan(numColumns Q,j->
            print("QENTRY "|toString i|" "|toString j|" "|toString Q_(i,j))));
    );
);
'''


def parse_macaulay(text, dimension):
    import sympy as sp
    from sdp_ipm.exact import rational
    fields = dict(re.findall(r"^(M2_VERSION|STATUS|RATIONAL_GRAM)\s+(.+)$", text, re.MULTILINE))
    metadata = {"backend_status": fields.get("STATUS", "no_status"),
                "macaulay2_version": fields.get("M2_VERSION"),
                "rational_gram_returned": fields.get("RATIONAL_GRAM") == "true"}
    if not metadata["rational_gram_returned"]:
        return None, metadata
    entries = re.findall(r"^QENTRY\s+(\d+)\s+(\d+)\s+([^\s]+)\s*$", text, re.MULTILINE)
    values = {}
    for i, j, value in entries:
        index = int(i), int(j)
        if not (0 <= index[0] < dimension and 0 <= index[1] < dimension) or index in values:
            raise ValueError("Duplicate or out-of-range M2 matrix entry")
        values[index] = rational(value)
    if len(values) != dimension**2:
        raise ValueError("Incomplete rational matrix in M2 output")
    return sp.ImmutableMatrix(dimension, dimension, lambda i, j: values[i, j]), metadata


def worker(args):
    import sympy as sp
    from sympy.external.gmpy import GROUND_TYPES
    from benchmarks.nvar_cases import quartic_case
    from sdp_ipm import SolverOptions, solve
    from sdp_ipm.exact import bit_size
    from sdp_ipm.sdpa import _run_process, run_sdpa
    directory = args.raw_directory.resolve()
    directory.mkdir(parents=True, exist_ok=True)
    row = {"status": "error", "verified_target": False, "exact_sos": False,
           "arithmetic_backend": GROUND_TYPES}
    started = time.perf_counter()
    try:
        case = quartic_case(args.nvariables, args.exponent)
        row["construction_seconds"] = time.perf_counter()-started
        tolerance = sp.Rational(1, 10**args.digits)
        solve_start = time.perf_counter()
        if args.worker == "exact":
            def progress(info, X):
                # A timeout still leaves an inspectable last completed iteration.
                if info.iteration % 10 == 0:
                    save_json(directory / "progress.json", {
                        "iteration": info.iteration, "phase": info.phase,
                        "bits_after_rounding": info.bits_after_rounding,
                        "elapsed_seconds": time.perf_counter()-started})
            result = solve(case.problem, tolerance,
                           options=SolverOptions(max_seconds=max(1, args.timeout-10)), callback=progress)
            Q = result.X
            row.update(iterations=result.iterations,
                       max_stored_iterate_bits=result.max_stored_iterate_bits,
                       peak_observed_matrix_bits=result.peak_observed_matrix_bits,
                       own_primal_dual_certificate=result.certificate.valid)
        elif args.worker == "SDPA-GMP":
            Q, y, metadata = run_sdpa(
                case.problem, args.sdpa_gmp, directory, digits=args.digits,
                settings_digits=args.sdpa_settings_digits or args.digits+2*args.exponent+12,
                lambda_star=args.sdpa_lambda, timeout=max(1, args.timeout-10))
            row.update(metadata)
            row["backend_status"] = row.pop("status", "unknown")
            projection_start = time.perf_counter()
            Q = project_gram(case.problem, Q)
            row["projection_seconds"] = time.perf_counter()-projection_start
        else:
            input_path = directory / "case.m2"
            input_path.write_text(macaulay_script(case, args.round_tol), encoding="ascii")
            process = _run_process([args.m2, "--script", str(input_path)],
                                   timeout=max(1, args.timeout-10), cwd=directory)
            (directory / "backend-stdout.txt").write_text(process.stdout, encoding="utf-8")
            (directory / "backend-stderr.txt").write_text(process.stderr, encoding="utf-8")
            row["backend_returncode"] = process.returncode
            if process.returncode:
                raise RuntimeError("Macaulay2/backend failed; see backend-stderr.txt")
            Q, metadata = parse_macaulay(process.stdout, case.problem.n)
            row.update(metadata)
        row["solve_and_reconstruction_seconds"] = time.perf_counter()-solve_start
        if Q is None:
            row["status"] = "no_rational_certificate"
        else:
            audit_start = time.perf_counter()
            row.update(audit_gram(case, Q, tolerance))
            row["audit_seconds"] = time.perf_counter()-audit_start
            row["status"] = ("certified" if row["verified_target"] else
                             "sos_only" if row["exact_sos"] else "verification_failed")
            row["gram_encoding_bits"] = bit_size(Q)
            # Store every candidate, including failures, for independent checks.
            save_json(directory / "candidate.json", {
                "format": "nvar-sos-gram-v1", "nvariables": args.nvariables,
                "scale_exponent": args.exponent, "tolerance": str(tolerance),
                "Q": [[str(v) for v in line] for line in Q.tolist()]})
    except Exception as exc:
        from sdp_ipm.solver import ResourceLimit
        status = ("timeout" if isinstance(exc, subprocess.TimeoutExpired) else
                  "resource_limit" if isinstance(exc, ResourceLimit) else "error")
        row.update(status=status,
                   error=f"{type(exc).__name__}: {exc}")
        if isinstance(exc, subprocess.TimeoutExpired):
            (directory / "backend-stdout.txt").write_text(exc.stdout or "", encoding="utf-8")
            (directory / "backend-stderr.txt").write_text(exc.stderr or "", encoding="utf-8")
    row["worker_seconds"] = time.perf_counter()-started
    save_json(directory / "worker-result.json", row)


def stop_process_tree(process):
    """Terminate nested backends, including those in separate POSIX sessions."""
    import psutil
    try:
        parent = psutil.Process(process.pid)
        children = parent.children(recursive=True)
        parent.suspend()
    except psutil.NoSuchProcess:
        children = []
    for child in reversed(children):
        try:
            child.kill()
        except psutil.NoSuchProcess:
            pass
    try:
        process.kill()
    except ProcessLookupError:
        pass
    process.wait()
    psutil.wait_procs(children, timeout=2)


def run_isolated(command, directory, timeout):
    """Same end-to-end timing and sampled process-tree RSS for every backend.

    RSS is summed across processes, so shared pages can be counted more than
    once. This is a sampled process-tree metric, NOT unique or peak allocated
    memory. Solver-only native RSS is retained separately when available.
    """
    import psutil
    directory.mkdir(parents=True, exist_ok=True)
    result_path = directory / "worker-result.json"
    result_path.unlink(missing_ok=True)
    (directory / "progress.json").unlink(missing_ok=True)
    peak = 0
    timed_out = False
    started = time.perf_counter()
    with (directory / "worker-stdout.txt").open("w", encoding="utf-8") as out, \
            (directory / "worker-stderr.txt").open("w", encoding="utf-8") as err:
        process = subprocess.Popen(command, stdout=out, stderr=err, cwd=ROOT,
                                   start_new_session=(os.name == "posix"))
        try:
            parent = psutil.Process(process.pid)
            while process.poll() is None:
                try:
                    members = [parent] + parent.children(recursive=True)
                except psutil.NoSuchProcess:
                    members = []
                rss = 0
                for member in members:
                    try:
                        rss += member.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                peak = max(peak, rss)
                if time.perf_counter()-started >= timeout:
                    timed_out = True
                    stop_process_tree(process)
                    break
                time.sleep(.05)
        except BaseException:
            stop_process_tree(process)
            raise
    elapsed = time.perf_counter()-started
    if timed_out:
        row = {"status": "timeout", "verified_target": False, "exact_sos": False}
    elif result_path.exists():
        row = json.loads(result_path.read_text(encoding="utf-8"))
        if process.returncode:
            row.update(status="worker_error", verified_target=False)
    else:
        row = {"status": "worker_error", "verified_target": False, "exact_sos": False,
               "error": "No worker result; inspect worker-stderr.txt"}
    row.update(wall_seconds=elapsed, sampled_tree_rss_bytes=peak or None,
               returncode=process.returncode)
    progress_path = directory / "progress.json"
    if progress_path.exists():
        row["last_progress"] = json.loads(progress_path.read_text())
    return row


def check_candidates(report_path):
    from benchmarks.nvar_cases import quartic_case
    from sdp_ipm.exact import matrix, rational
    data = json.loads(report_path.read_text(encoding="utf-8"))
    checked = 0
    for row in data["results"]:
        if not row.get("verified_target"):
            continue
        candidate_path = report_path.parent / row["raw_directory"] / "candidate.json"
        candidate = json.loads(candidate_path.read_text(encoding="utf-8"))
        if candidate.get("format") != "nvar-sos-gram-v1":
            raise ValueError("Unknown candidate format")
        if (candidate["nvariables"] != row["nvariables"] or
                candidate["scale_exponent"] != row["scale_exponent"] or
                rational(candidate["tolerance"]) != rational(row["tolerance"])):
            raise ValueError("Candidate metadata does not match benchmark")
        case = quartic_case(row["nvariables"], row["scale_exponent"])
        audit = audit_gram(case, matrix(candidate["Q"]), rational(row["tolerance"]))
        if not audit["verified_target"]:
            raise ValueError(f"Certificate failed: {candidate_path}")
        checked += 1
    print(f"Independently rechecked {checked} successful Gram certificates.")


def resolve_executable(value):
    if not value:
        return None
    path = shutil.which(value)
    if path:
        return str(Path(path).resolve())
    candidate = Path(value).resolve()
    return str(candidate) if candidate.is_file() and os.access(candidate, os.X_OK) else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variables", type=int, nargs="+", default=[2, 3, 4, 5])
    parser.add_argument("--scale-exponents", type=int, nargs="+", default=[0])
    parser.add_argument("--digits", type=int, default=6)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--timeout", type=float, default=120)
    parser.add_argument("--solvers", nargs="+", choices=SOLVERS, default=list(SOLVERS))
    parser.add_argument("--sdpa-gmp", default=str(ROOT / "tmp/sdpa-gmp/sdpa_gmp"))
    parser.add_argument("--m2", default="M2")
    parser.add_argument("--sdpa-lambda", default="1e4")
    parser.add_argument("--sdpa-settings-digits", type=int)
    parser.add_argument("--round-tol", type=int, default=3)
    parser.add_argument("--output", type=Path, default=Path("benchmarks/scratch/nvar_results.json"))
    parser.add_argument("--no-plots", action="store_true")
    parser.add_argument("--plot-only", type=Path, help="Regenerate plots/CSV without rerunning solvers")
    parser.add_argument("--check", type=Path, help="Recheck successful saved Gram certificates")
    parser.add_argument("--worker", choices=SOLVERS, help=argparse.SUPPRESS)
    parser.add_argument("--nvariables", type=int, help=argparse.SUPPRESS)
    parser.add_argument("--exponent", type=int, help=argparse.SUPPRESS)
    parser.add_argument("--raw-directory", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.plot_only:
        from benchmarks.plot_nvar import plot_report
        plot_report(args.plot_only)
        return
    if args.check:
        check_candidates(args.check)
        return
    if (any(n < 2 for n in args.variables) or any(k < 0 for k in args.scale_exponents)
            or args.digits <= 0 or args.repeats <= 0 or not math.isfinite(args.timeout)
            or args.timeout <= 10 or not 1 <= args.round_tol < 32
            or args.sdpa_settings_digits is not None and args.sdpa_settings_digits <= 0):
        parser.error("Require n>=2, k>=0, positive digits/repeats, timeout>10, and 1<=round-tol<32")
    if args.worker:
        worker(args)
        return
    # Fail early on missing Python dependencies, before starting a long sweep.
    import psutil
    if not args.no_plots:
        import matplotlib
    args.output = args.output.resolve()
    if args.output.exists():
        parser.error("Output exists. Choose a new --output name to preserve previous experiments.")
    args.m2 = resolve_executable(args.m2)
    args.sdpa_gmp = resolve_executable(args.sdpa_gmp)
    settings = {name: getattr(args, name) for name in
                ("variables", "scale_exponents", "digits", "repeats", "timeout", "solvers",
                 "sdpa_lambda", "sdpa_settings_digits", "round_tol")}
    report = {"format": "nvar-sos-benchmark-v1", "created_utc": datetime.now(timezone.utc).isoformat(),
              "platform": platform.platform(), "python": sys.version, "settings": settings,
              "protocol": {
                  "family": "(sum_i 10**floor(k*i/(n-1))*x_i**2)**2; full degree-two monomial basis",
                  "objective": "min trace(Q); exact optimum=sum_i a_i**2",
                  "initialization": "Exact gets a known PD start. Other backends initialize themselves.",
                  "interpretation": "Structured optimization controls, NOT SOS discovery or Artin multiplier searches.",
                  "success": "Exact polynomial identity, exact PSD, and absolute objective gap <= 10**(-digits).",
                  "reconstruction": "GMP gets exact affine projection. M2 uses built-in rational recovery. Neither uses the optimum.",
                  "timing": "Fresh worker wall time includes imports, instance construction, backend startup, solve, reconstruction, audit, export.",
                  "memory": "50ms sampled sum of worker+descendant RSS; shared pages may be double-counted; not peak unique memory.",
                  "failure": "Timeout/error/no rational certificate are failures under tested settings, not proofs of impossibility.",
                  "m2_tolerance": "CSDP package defaults; --digits changes the common exact audit, not CSDP's internal tolerance.",
              }, "results": []}
    report["versions"] = {}
    for package in ("sympy", "psutil", "numpy", "gmpy2", "python-flint", "matplotlib"):
        try:
            report["versions"][package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            report["versions"][package] = None
    source_files = list((ROOT / "src/sdp_ipm").glob("*.py")) + list((ROOT / "benchmarks").glob("*.py"))
    report["source_sha256"] = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in sorted(source_files)}
    report["executables"] = {name: {"path": path, "sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest()}
                             for name, path in (("M2", args.m2), ("SDPA-GMP", args.sdpa_gmp),
                                                ("csdp", shutil.which("csdp"))) if path}
    save_json(args.output, report)
    jobs = [(n, k, r, solver) for k in sorted(set(args.scale_exponents))
            for n in sorted(set(args.variables)) for r in range(args.repeats)
            for solver in args.solvers[r % len(args.solvers):]+args.solvers[:r % len(args.solvers)]]
    for index, (n, k, repetition, solver) in enumerate(jobs, 1):
        N, m = math.comb(n+1, 2), math.comb(n+3, 4)
        directory = args.output.parent / (args.output.stem+"-raw") / f"n{n}-k{k}-{solver.lower()}-r{repetition}"
        row = {"nvariables": n, "scale_exponent": k, "gram_dimension": N, "constraints": m,
               "affine_dimension": N*(N+1)//2-m, "polynomial_degree": 4,
               "solver": solver, "repetition": repetition, "tolerance": f"1e-{args.digits}",
               "raw_directory": str(directory.relative_to(args.output.parent)).replace(os.sep, "/")}
        if solver == "M2-CSDP" and not args.m2 or solver == "SDPA-GMP" and not args.sdpa_gmp:
            row.update(status="skipped", reason="Executable unavailable; use WSL or configure its path",
                       verified_target=False, exact_sos=False)
        else:
            command = [sys.executable, str(Path(__file__).resolve()), "--worker", solver,
                       "--nvariables", str(n), "--exponent", str(k), "--digits", str(args.digits),
                       "--timeout", str(args.timeout), "--raw-directory", str(directory),
                       "--sdpa-lambda", args.sdpa_lambda, "--round-tol", str(args.round_tol)]
            if args.sdpa_gmp:
                command += ["--sdpa-gmp", args.sdpa_gmp]
            if args.m2:
                command += ["--m2", args.m2]
            if args.sdpa_settings_digits:
                command += ["--sdpa-settings-digits", str(args.sdpa_settings_digits)]
            row["command"] = command
            row.update(run_isolated(command, directory, args.timeout))
        report["results"].append(row)
        save_json(args.output, report)
        print(f"[{index}/{len(jobs)}] n={n} N={N} k={k} {solver} r={repetition}: "
              f"{row['status']}  {row.get('wall_seconds', 0):.2f}s", flush=True)
    if not args.no_plots:
        from benchmarks.plot_nvar import plot_report
        plot_report(args.output)


if __name__ == "__main__":
    main()
