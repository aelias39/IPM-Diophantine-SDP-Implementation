"""Reproducible isolated-process comparisons, including exact original-data audits.

Run: python benchmarks/run.py --digits 40 --repeats 3 --cases sqrt2 hidden_gap sos_12 sos_20
Optional: --sdpa-gmp C:/path/to/sdpa_gmp.exe
"""

import argparse
import importlib.metadata
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from time import perf_counter

# Also works from a source checkout before pip install -e .
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))


def peak_rss_bytes():
    """OS process high-water working set; includes Python and imported libraries."""
    if os.name == "nt":
        import ctypes
        from ctypes import wintypes
        class Counters(ctypes.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + [
                (name, ctypes.c_size_t) for name in
                ("PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage",
                 "QuotaPagedPoolUsage", "QuotaPeakNonPagedPoolUsage", "QuotaNonPagedPoolUsage",
                 "PagefileUsage", "PeakPagefileUsage")]
        counters = Counters()
        counters.cb = ctypes.sizeof(counters)
        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.GetCurrentProcess.restype = wintypes.HANDLE
        psapi = ctypes.WinDLL("psapi", use_last_error=True)
        psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
        if psapi.GetProcessMemoryInfo(kernel.GetCurrentProcess(), ctypes.byref(counters), counters.cb):
            return counters.PeakWorkingSetSize
        return None
    import resource
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value if sys.platform == "darwin" else value*1024


def cases():
    from sdp_ipm.instances import suite
    from sdp_ipm.sos import large_coefficient_case, rotated_large_coefficient_case
    return {c.name: c for c in suite() +
            [large_coefficient_case(k) for k in (0, 6, 12, 20)] +
            [rotated_large_coefficient_case(k) for k in (0, 6, 12, 20)]}


def audit(case, X, y, tolerance):
    import sympy as sp
    from sdp_ipm import verify_certificate
    from sdp_ipm.exact import inner, is_psd
    from sdp_ipm.sos import gram_polynomial
    problem = case.problem
    certificate = verify_certificate(problem, X, y, tolerance)
    residual = max((abs(inner(a, X)-b) for a, b in zip(problem.A, problem.b)), default=sp.S.Zero)
    slack = problem.C - sum((v*a for v, a in zip(y, problem.A)), sp.zeros(problem.n))
    error = sp.Abs(certificate.primal_objective-case.optimum)
    relaxed_cone = is_psd(X + tolerance*sp.eye(problem.n)) and is_psd(slack + tolerance*sp.eye(problem.n))
    result = {
        "exact_certificate": certificate.valid,
        "exact_primal_feasible": certificate.primal_feasible,
        "exact_dual_feasible": certificate.dual_feasible,
        "objective": str(certificate.primal_objective.evalf(25)),
        "objective_error": str(error.evalf(10)),
        "equality_residual": str(residual.evalf(10)),
        "duality_gap": str(certificate.gap.evalf(10)),
        "meets_numerical_target": bool(residual <= tolerance and error <= tolerance and
                                        abs(certificate.gap) <= tolerance and relaxed_cone),
    }
    if hasattr(case, "polynomial"):
        result["exact_polynomial_identity"] = gram_polynomial(X, case.monomials) == case.polynomial
    return result


def project_and_certify(problem, X, y, tolerance):
    """Give the numerical baseline a fair chance at an EXACT certificate too.

    Orthogonally project onto the rational equalities, then check both PSD cones
    and the absolute gap. Projection alone proves nothing about positivity.
    This does not use the known optimum and never repairs a failed certificate
    by declaring a numerical tolerance sufficient.
    """
    import sympy as sp
    from sdp_ipm import verify_certificate
    from sdp_ipm.exact import inner
    from sdp_ipm.problem import Geometry
    geometry = Geometry(problem)
    residual = sp.Matrix([inner(a, X)-b for a, b in zip(geometry.A, geometry.b)])
    projected = X - geometry.adjoint(geometry.gram_inverse * residual)
    return projected, verify_certificate(problem, projected, y, tolerance)


def worker(args):
    import sympy as sp
    from sdp_ipm import SolverOptions, solve
    from sdp_ipm.sdpa import run_sdpa
    from sympy.external.gmpy import GROUND_TYPES
    case = cases()[args.case]
    tolerance = sp.Rational(1, 10**args.digits)
    result = {"case": args.case, "solver": args.worker, "tolerance": str(tolerance),
              "arithmetic_backend": GROUND_TYPES}
    if args.worker == "exact":
        started = perf_counter()
        answer = solve(case.problem, tolerance, options=SolverOptions(max_seconds=args.timeout-5))
        result.update(seconds=perf_counter()-started, status="certified",
                      iterations=answer.iterations, max_stored_iterate_bits=answer.max_stored_iterate_bits,
                      peak_observed_matrix_bits=answer.peak_observed_matrix_bits)
        X, y = answer.X, answer.y
        from sdp_ipm.serialization import write_certificate
        certificate_path = Path(args.raw_directory).resolve() / "certificate.json"
        write_certificate(certificate_path, case.problem, X, y, tolerance)
        result["certificate_file"] = str(certificate_path)
    elif args.worker in ("SDPA", "SDPA-GMP"):
        executable = args.sdpa_gmp if args.worker == "SDPA-GMP" else args.sdpa
        X, y, metadata = run_sdpa(case.problem, executable, args.raw_directory,
                                 digits=args.digits, timeout=args.timeout-5, gmp=args.worker == "SDPA-GMP",
                                 settings_digits=args.sdpa_settings_digits, lambda_star=args.sdpa_lambda)
        result.update(metadata)
        if args.worker == "SDPA-GMP":
            started = perf_counter()
            projected, certificate = project_and_certify(case.problem, X, y, tolerance)
            result["certification_seconds"] = perf_counter()-started
            result["solve_and_certify_seconds"] = result["seconds"]+result["certification_seconds"]
            result["projected_exact_certificate"] = certificate.valid
            result["projection_max_entry_change"] = str(max(abs(v) for v in projected-X))
            if certificate.valid:
                from sdp_ipm.serialization import write_certificate
                path = Path(args.raw_directory).resolve() / "projected-certificate.json"
                write_certificate(path, case.problem, projected, y, tolerance)
                result["projected_certificate_file"] = str(path)
    else:
        import cvxpy as cp
        import numpy as np
        if args.worker not in cp.installed_solvers():
            return dict(result, status="skipped", reason="solver not installed")
        p = case.problem
        array = lambda a: np.array(a.tolist(), dtype=float)
        Xvar = cp.Variable((p.n, p.n), symmetric=True)
        constraints = [cp.sum(cp.multiply(array(a), Xvar)) == float(b) for a, b in zip(p.A, p.b)]
        model = cp.Problem(cp.Minimize(cp.sum(cp.multiply(array(p.C), Xvar))), constraints + [Xvar >> 0])
        # Request the same target; when it is below binary64's capability,
        # solver failure/inaccurate status is retained as evidence, not hidden.
        tol = float(tolerance)
        settings = ({"tol_gap_abs": tol, "tol_gap_rel": tol, "tol_feas": tol, "max_iter": 500}
                    if args.worker == "CLARABEL" else
                    {"eps_abs": tol, "eps_rel": tol, "max_iters": 100000})
        started = perf_counter()
        model.solve(solver=args.worker, **settings)
        result.update(seconds=perf_counter()-started, status=model.status, requested_settings=settings)
        if Xvar.value is None or any(c.dual_value is None for c in constraints):
            return dict(result, reason="no primal/dual candidate returned")
        # Interpret the actual returned binary numbers exactly for the audit.
        X = sp.ImmutableMatrix([[sp.Rational(float(v)) for v in row] for row in Xvar.value])
        y = sp.ImmutableMatrix([-sp.Rational(float(c.dual_value)) for c in constraints])
    result.update(audit(case, X, y, tolerance))
    result["peak_rss_bytes"] = (result.get("child_peak_rss_bytes") if args.worker in ("SDPA", "SDPA-GMP")
                                else peak_rss_bytes())
    if args.worker in ("SDPA", "SDPA-GMP"):
        result["python_worker_peak_rss_bytes"] = peak_rss_bytes()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=int, default=35)
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument("--cases", nargs="+", default=["sqrt2", "hidden_gap", "sos_12", "sos_20"])
    parser.add_argument("--solvers", nargs="+", default=["exact", "CLARABEL", "SCS", "SDPA-GMP"])
    parser.add_argument("--sdpa-gmp", default=shutil.which("sdpa_gmp"))
    parser.add_argument("--sdpa", default=shutil.which("sdpa"))
    parser.add_argument("--sdpa-lambda", default="1e4", help="SDPA initial scale lambdaStar (decimal)")
    parser.add_argument("--sdpa-settings-digits", type=int,
                        help="Tighten SDPA's relative stopping tolerance independently of the absolute audit target")
    parser.add_argument("--timeout", type=float, default=300)
    parser.add_argument("--output", type=Path, default=Path("benchmarks/scratch/results.json"))
    parser.add_argument("--worker", choices=["exact", "CLARABEL", "SCS", "SDPA-GMP", "SDPA"])
    parser.add_argument("--case")
    parser.add_argument("--raw-directory", default="tmp/sdpa")
    args = parser.parse_args()
    if args.digits <= 0 or args.repeats <= 0 or args.timeout <= 5:
        parser.error("digits and repeats must be positive; timeout must exceed 5 seconds")
    available = cases()
    if any(name not in available for name in args.cases):
        parser.error(f"cases must be selected from {list(available)}")
    if any(name not in ["exact", "CLARABEL", "SCS", "SDPA-GMP", "SDPA"] for name in args.solvers):
        parser.error("Unknown solver")
    if args.worker:
        try:
            result = worker(args)
        except Exception as exc:
            result = {"case": args.case, "solver": args.worker, "status": "error",
                      "error": f"{type(exc).__name__}: {exc}"}
        print(json.dumps(result))
        return
    versions = {}
    for package in ("sympy", "gmpy2", "python-flint", "cvxpy", "clarabel", "scs", "numpy"):
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = None
    report = {"platform": platform.platform(), "python": sys.version, "versions": versions,
              "digits": args.digits, "repeats": args.repeats,
              "protocol": "Fresh process per trial; seconds exclude imports and include solve; exact audits untimed. "
                          "Exact RSS includes interpreter/imports; native SDPA RSS uses GNU time when available. "
                          "GMP also gets an independently timed rational projection/certificate attempt. "
                          "Different feasibility initialization costs; synthetic cases only.", "results": []}
    root = Path(__file__).resolve().parents[1]
    report["source_sha256"] = {str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in sorted((root / "src" / "sdp_ipm").glob("*.py"))}
    if args.sdpa:
        report["sdpa_executable_sha256"] = hashlib.sha256(Path(args.sdpa).read_bytes()).hexdigest()
    if args.sdpa_gmp:
        report["sdpa_gmp_executable_sha256"] = hashlib.sha256(Path(args.sdpa_gmp).read_bytes()).hexdigest()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    for case in args.cases:
        for solver in args.solvers:
            for repetition in range(args.repeats):
                if (solver == "SDPA-GMP" and not args.sdpa_gmp) or (solver == "SDPA" and not args.sdpa):
                    row = {"case": case, "solver": solver, "status": "skipped", "reason": "no executable configured"}
                else:
                    command = [sys.executable, str(Path(__file__).resolve()), "--worker", solver,
                               "--case", case, "--digits", str(args.digits), "--timeout", str(args.timeout)]
                    if args.sdpa_gmp:
                        command += ["--sdpa-gmp", str(Path(args.sdpa_gmp).resolve())]
                    if args.sdpa:
                        command += ["--sdpa", str(Path(args.sdpa).resolve())]
                    command += ["--sdpa-lambda", args.sdpa_lambda]
                    if args.sdpa_settings_digits is not None:
                        command += ["--sdpa-settings-digits", str(args.sdpa_settings_digits)]
                    command += ["--raw-directory",
                                str(args.output.parent.resolve() / (args.output.stem + "-raw") /
                                    f"{solver.lower()}-{case}-{args.digits}digits-{repetition}")]
                    try:
                        run = subprocess.run(command, capture_output=True, text=True, timeout=args.timeout)
                        row = json.loads(run.stdout.strip().splitlines()[-1])
                        row["stderr"] = run.stderr.strip()
                    except subprocess.TimeoutExpired:
                        row = {"case": case, "solver": solver, "status": "timeout"}
                    except (ValueError, IndexError) as exc:
                        row = {"case": case, "solver": solver, "status": "worker_error", "error": str(exc)}
                row["repetition"] = repetition
                report["results"].append(row)
                args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
                print(case, solver, row["status"], row.get("seconds", ""), flush=True)


if __name__ == "__main__":
    main()
