"""Profile the unchanged optimizer and separately audit every rounded iterate.

Run from the repository: python benchmarks/profile_solver.py --cases sqrt2
cProfile is in Python's standard library; only plotting needs the benchmark extra.
Profiling and additional exact audit work are deliberately separate from timing.
"""

import argparse
from contextlib import ExitStack
import cProfile
import csv
from dataclasses import asdict, replace
import hashlib
import io
import json
from pathlib import Path
import platform
import pstats
import re
import sys
from time import perf_counter, process_time
from unittest.mock import patch

import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.core.cache import clear_cache
from sympy.external.gmpy import GROUND_TYPES

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from benchmarks.nvar_cases import quartic_case
from sdp_ipm import SDPProblem, SolverOptions, verify_certificate
from sdp_ipm import solver
from sdp_ipm.exact import bit_size, inner, inverse, is_psd
from sdp_ipm.instances import TestInstance, suite, transformed_trace
from sdp_ipm.serialization import check_certificate_file, write_certificate
from sdp_ipm.sos import gram_polynomial, rotated_large_coefficient_case


def require(condition, message):
    # Do not use assertions: audits must also run under python -O.
    if not condition:
        raise ArithmeticError(message)


def symbolic(value):
    """Convert native storage in the separate audit, outside baseline timings."""
    return value.to_Matrix() if isinstance(value, DomainMatrix) else value


def symbolic_step(step):
    return replace(step, direction=symbolic(step.direction),
                   inverse=symbolic(step.inverse), multipliers=symbolic(step.multipliers))


def exact_text(value):
    """Lossless scalar text without Python's decimal integer conversion limit."""
    value = sp.Rational(value)
    if max(abs(int(value.p)).bit_length(), int(value.q).bit_length()) < 2048:
        return str(value)
    return f"{hex(int(value.p))}/{hex(int(value.q))}"


def decode_exact(text):
    if "0x" in text:
        p, q = text.split("/")
        return sp.Rational(int(p, 16), int(q, 16))
    return sp.Rational(text)


def rows(matrix):
    return [[exact_text(v) for v in row] for row in matrix.tolist()]


def display(value):
    """Approximate values are for tables/plots only, never correctness decisions."""
    return float(sp.N(value, 17))


def root_display(value):
    # Convert BEFORE taking a display-only root. Exact sqrt on a large rational
    # can trigger costly integer factorization (and a SymPy/mpz overflow).
    return float(sp.sqrt(sp.N(value, 20)))


def largest_entry_bits(matrix):
    return max((max(abs(int(v.p)).bit_length(), int(v.q).bit_length())
                for v in matrix), default=0)


def make_case(name):
    if name == "offcenter_trace":
        return TestInstance(name, SDPProblem(sp.diag(0, 1), [sp.eye(2)], [1],
                            sp.diag(sp.Rational(1, 100), sp.Rational(99, 100))),
                            sp.S.Zero, "Noncentral start exercises phase I.")
    if name.startswith("dense_"):
        return transformed_trace(int(name.removeprefix("dense_")))
    match = re.fullmatch(r"quartic_n(\d+)_k(\d+)", name)
    if match:
        return quartic_case(*(int(v) for v in match.groups()))
    if name.startswith("rotated_sos_"):
        return rotated_large_coefficient_case(int(name.removeprefix("rotated_sos_")))
    for case in suite():
        if case.name == name:
            return case
    raise ValueError(f"Unknown case: {name}")


def check_newton(geometry, X, C, parameter, step):
    """Check exact Newton equations, not just the solver's decrement guard.

    The Hessian is positive definite on the affine tangent space at a PD X.
    Tangency and a zero stationarity residual thus characterize its Newton step.
    """
    require(X * step.inverse == sp.eye(X.rows), "Incorrect Newton inverse")
    require(step.direction == step.direction.T, "Nonsymmetric Newton direction")
    require(all(inner(a, step.direction) == 0 for a in geometry.problem.A),
            "Newton direction left the equality tangent space")
    residual = (step.inverse * step.direction * step.inverse + parameter*C
                - step.inverse - geometry.adjoint(step.multipliers))
    require(residual == sp.zeros(X.rows), "Nonzero Newton stationarity residual")
    measured = sp.trace((step.inverse * step.direction)**2)
    require(measured == step.decrement_squared and measured >= 0,
            "Incorrect Newton decrement")


def measure_rounding(problem, before, after, reported_error):
    """Independent recomputation using the UNROUNDED point's local norm.

    Matrix storage proxy counts both triangles; it is neither RSS nor entry bits.
    The perturbation is not distance to the unknown optimizer. Objective error
    against the known optimum is recorded separately by IterationAudit.
    """
    for name, matrix in (("before", before), ("after", after)):
        require(is_psd(matrix, strict=True), f"{name}: not positive definite")
        require(all(inner(a, matrix) == b for a, b in zip(problem.A, problem.b)),
                f"{name}: equality residual is not zero")
    inv = inverse(before)
    require(before * inv == sp.eye(before.rows), "Incorrect rounding-audit inverse")
    delta = after - before
    local2 = sp.trace((inv * delta)**2)
    require(local2 == reported_error, "Reported rounding error disagrees with audit")
    require(0 <= local2 < sp.Rational(1, 1024), "Local rounding budget violated")
    frob2 = inner(delta, delta)
    return {
        "changed_entries": sum(a != b for a, b in zip(before, after)),
        "bits_before": bit_size(before), "bits_after": bit_size(after),
        "max_entry_bits_before": largest_entry_bits(before),
        "max_entry_bits_after": largest_entry_bits(after),
        "local_error_squared_exact": exact_text(local2),
        "local_error": root_display(local2),
        "frobenius_error_squared_exact": exact_text(frob2),
        "relative_frobenius_error": root_display(frob2 / inner(before, before)),
        "objective_change_exact": exact_text(inner(problem.C, delta)),
        "objective_change": display(inner(problem.C, delta)),
        "equalities_exact": True, "positive_definite": True,
    }


class IterationAudit:
    """Temporary observers for a single-threaded diagnostic run, not production.

    Wrappers call the original functions unchanged and restore them even on error.
    The expensive audit never runs in the baseline or cProfile pass. Timed routine
    calls exclude our post-call checks, but still include wrapper/timer overhead.
    """

    def __init__(self, case, rounding=True, snapshot_iterations=(1, 2, 10)):
        self.case, self.rounding = case, rounding
        self.snapshot_iterations = set(snapshot_iterations)
        self.records, self.snapshots = [], []
        self.last_snapshot = None
        self.newton_checks = self.coordinate_checks = 0
        self.pending = self.last_newton = None
        self.last_coordinate_calls = []
        self.stack = ExitStack()

    def __enter__(self):
        original_newton, original_round, original_cf = (
            solver.newton_step, solver.round_iterate, solver.diophantine)

        def newton(geometry, X, C, parameter, **kwargs):
            result = original_newton(geometry, X, C, parameter, **kwargs)
            checked = symbolic_step(result)
            check_newton(geometry, symbolic(X), symbolic(C), parameter, checked)
            self.newton_checks += 1
            self.last_newton = (geometry, symbolic(X), symbolic(C), parameter, checked)
            return result

        def approximate(value, epsilon):
            started = perf_counter()
            result = original_cf(value, epsilon)
            elapsed = perf_counter() - started
            require(abs(value - result) < epsilon / result.q,
                    "Continued-fraction approximation bound violated")
            require(1 <= result.q <= 1/epsilon, "Denominator bound violated")
            self.coordinate_checks += 1
            self.last_coordinate_calls.append((value != result, elapsed))
            return result

        def rounding(geometry, X):
            self.last_coordinate_calls = []
            started = perf_counter()
            rounded, error2 = original_round(geometry, X)
            elapsed = perf_counter() - started
            _, _, cost, parameter, _ = self.last_newton
            # Audit-only extra Newton solve at the point BEFORE compression.
            before_step = original_newton(geometry, X, cost, parameter)
            check_newton(geometry, symbolic(X), cost, parameter, symbolic_step(before_step))
            self.newton_checks += 1
            require(before_step.decrement_squared <= sp.Rational(1, 4096),
                    "Two-step pre-rounding centrality bound violated")
            before_matrix, after_matrix = symbolic(X), symbolic(rounded)
            record = measure_rounding(self.case.problem, before_matrix, after_matrix, error2)
            record.update({
                "rounding_seconds_in_audit": elapsed,
                "diophantine_seconds_in_audit": sum(v for _, v in self.last_coordinate_calls),
                "coordinate_calls": len(self.last_coordinate_calls),
                "changed_coordinates": sum(v for v, _ in self.last_coordinate_calls),
                "decrement_before": root_display(before_step.decrement_squared),
                "objective_gap_before": display(inner(self.case.problem.C, before_matrix) - self.case.optimum),
            })
            self.pending = (record, sp.ImmutableMatrix(before_matrix), sp.ImmutableMatrix(after_matrix))
            return rounded, error2

        self.stack.enter_context(patch.object(solver, "newton_step", newton))
        self.stack.enter_context(patch.object(solver, "diophantine", approximate))
        self.stack.enter_context(patch.object(solver, "round_iterate", rounding))
        return self

    def __exit__(self, *args):
        return self.stack.__exit__(*args)

    def callback(self, info, X):
        if self.rounding:
            require(self.pending is not None, "Missing rounding observation")
            record, before, after = self.pending
            require(X == after, "Audited matrix differs from stored iterate")
        else:
            before = after = X
            record = measure_rounding(self.case.problem, X, X, sp.S.Zero)
            record.update({"coordinate_calls": 0, "changed_coordinates": 0,
                           "rounding_seconds_in_audit": 0., "diophantine_seconds_in_audit": 0.,
                           "decrement_before": root_display(info.decrement_squared),
                           "objective_gap_before": display(inner(self.case.problem.C, X) - self.case.optimum)})
        require(record["bits_before"] == info.bits_before_rounding and
                record["bits_after"] == info.bits_after_rounding,
                "Solver history disagrees with independently measured bits")
        require(decode_exact(record["local_error_squared_exact"]) == info.rounding_error_squared,
                "Solver history disagrees with independently measured error")
        geometry, point, cost, parameter, step = self.last_newton
        require(point == X and parameter == info.eta, "Stale post-rounding Newton data")
        require(step.decrement_squared == info.decrement_squared <= sp.Rational(1, 256),
                "Post-rounding centrality bound violated")
        gap = None
        if info.phase == "optimization":
            require(cost == self.case.problem.C, "Incorrect phase-II cost")
            dual = geometry.original_multipliers(step.multipliers / parameter)
            cert = verify_certificate(self.case.problem, X, dual, 1)
            require(cert.primal_feasible and cert.dual_feasible and cert.gap >= 0,
                    "Invalid intermediate primal-dual pair")
            require(cert.dual_objective <= self.case.optimum <= cert.primal_objective,
                    "Analytical optimum not bracketed by intermediate certificate")
            gap = exact_text(cert.gap)
        record.update({"iteration": info.iteration, "phase": info.phase,
                       "parameter_exact": exact_text(info.eta),
                       "decrement_after": root_display(info.decrement_squared),
                       "objective_gap_after": display(inner(self.case.problem.C, X) - self.case.optimum),
                       "certified_gap_exact": gap})
        self.records.append(record)
        snapshot = {"iteration": info.iteration, "phase": info.phase,
                    "before": rows(before), "after": rows(after)}
        self.last_snapshot = snapshot
        if info.iteration in self.snapshot_iterations:
            self.snapshots.append(snapshot)
        self.pending = None

    def summary(self):
        records = self.records
        return {"completed_iterations": len(records), "newton_equations_checked": self.newton_checks,
                "coordinate_approximations_checked": self.coordinate_checks,
                "rounding_changed_matrix": sum(r["changed_entries"] > 0 for r in records),
                "rounding_reduced_matrix_bits": sum(r["bits_after"] < r["bits_before"] for r in records),
                "rounding_increased_matrix_bits": sum(r["bits_after"] > r["bits_before"] for r in records),
                "max_bits_before": max((r["bits_before"] for r in records), default=0),
                "max_bits_after": max((r["bits_after"] for r in records), default=0),
                "max_local_error": max((r["local_error"] for r in records), default=0),
                "max_decrement_after": max((r["decrement_after"] for r in records), default=0)}


def profile_tables(profiler, folder):
    profiler.dump_stats(str(folder / "solver.prof"))
    stream = io.StringIO()
    stats = pstats.Stats(profiler, stream=stream)
    stats.sort_stats("cumulative").print_stats(35)
    stats.sort_stats("tottime").print_stats(25)
    stats.sort_stats("cumulative").print_stats(r"sdp_ipm")
    (folder / "profile.txt").write_text(stream.getvalue(), encoding="utf-8")
    functions = []
    for (filename, line, name), (primitive, calls, own, cumulative, _) in stats.stats.items():
        functions.append({"file": filename, "line": line, "function": name, "calls": calls,
                          "primitive_calls": primitive, "self_seconds": own,
                          "cumulative_seconds": cumulative})
    functions.sort(key=lambda r: r["cumulative_seconds"], reverse=True)
    with (folder / "functions.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(functions[0]))
        writer.writeheader()
        writer.writerows(functions)
    wanted = {"newton_step", "round_iterate", "diophantine", "inverse", "is_psd", "bit_size", "solve"}
    return [r for r in functions if "sdp_ipm" in r["file"] and r["function"] in wanted]


def run_pass(case, tolerance, options, mode, folder, repetition=1):
    folder.mkdir(parents=True, exist_ok=True)
    clear_cache()  # Same cold SymPy expression cache; imports/construction excluded.
    profiler = cProfile.Profile() if mode == "profile" else None
    audit = IterationAudit(case, options.rounding) if mode == "audit" else None
    info = {"mode": mode, "repetition": repetition, "status": "running", "completed_iterations": 0}
    def count(iteration, X):
        info["completed_iterations"] = iteration.iteration
        if audit is not None:
            audit.callback(iteration, X)
    result = None
    started = perf_counter()
    cpu_started = process_time()
    try:
        with audit if audit is not None else ExitStack():
            if profiler is not None:
                profiler.enable()
            try:
                result = solver.solve(case.problem, tolerance, options=options, callback=count)
            finally:
                if profiler is not None:
                    profiler.disable()
        info["status"] = "solved"
    except solver.ResourceLimit as exc:
        info.update(status="resource_limit", error=str(exc))
    except solver.IterationLimit as exc:
        info.update(status="iteration_limit", error=str(exc))
    except Exception as exc:
        info.update(status="error", error=f"{type(exc).__name__}: {exc}")
    info["wall_seconds"] = perf_counter() - started
    info["cpu_seconds"] = process_time() - cpu_started
    if profiler is not None:
        info["profile_functions"] = profile_tables(profiler, folder)
    if audit is not None:
        info["audit"] = audit.summary()
        with (folder / "iterations.jsonl").open("w", encoding="utf-8") as stream:
            for row in audit.records:
                stream.write(json.dumps(row) + "\n")
        if audit.records:
            with (folder / "iterations.csv").open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(audit.records[0]))
                writer.writeheader()
                writer.writerows(audit.records)
        snapshots = list(audit.snapshots)
        if audit.last_snapshot is not None and audit.last_snapshot not in snapshots:
            snapshots.append(audit.last_snapshot)
        (folder / "matrices.json").write_text(json.dumps(snapshots, indent=2) + "\n", encoding="utf-8")
    if result is not None:
        checked = perf_counter()
        try:
            path = folder / f"certificate-{mode}-{repetition}.json"
            write_certificate(path, case.problem, result.X, result.y, tolerance)
            require(check_certificate_file(path).valid, "Saved certificate failed exact recheck")
            require(result.certificate.dual_objective <= case.optimum <= result.objective,
                    "Known optimum not bracketed")
            require(result.objective - case.optimum <= tolerance, "Known objective error exceeds tolerance")
            if hasattr(case, "polynomial"):
                require(gram_polynomial(result.X, case.monomials) == case.polynomial,
                        "SOS coefficient identity failed")
            info.update(status="certified", gap_exact=exact_text(result.gap),
                        objective_error=display(result.objective-case.optimum),
                        iterations=result.iterations, phase1_iterations=result.phase1_iterations,
                        phase2_iterations=result.phase2_iterations,
                        max_stored_iterate_bits=result.max_stored_iterate_bits,
                        peak_observed_matrix_bits=result.peak_observed_matrix_bits,
                        solution_sha256=hashlib.sha256(json.dumps([rows(result.X), rows(result.y)]).encode()).hexdigest())
        except Exception as exc:
            info.update(status="verification_failed", error=f"{type(exc).__name__}: {exc}")
        info["independent_verification_seconds"] = perf_counter() - checked
    return info


def profile_stage_times(functions):
    """Distinguish the top-level optimizer from ExactFactorization.solve()."""
    return {p["function"]: p["cumulative_seconds"] for p in functions
            if p["function"] != "solve" or
            p["file"].replace("\\", "/").rsplit("/", 1)[-1] == "solver.py"}


def plot_case(folder, summary):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    data = folder / "iterations.jsonl"
    records = [json.loads(line) for line in data.read_text(encoding="utf-8").splitlines()] if data.exists() else []
    if not records:
        return
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    iterations = [r["iteration"] for r in records]
    def curve(ax, field, label):
        ax.plot(iterations, [r[field] if r[field] > 0 else float("nan") for r in records], label=label)
    ax = axes[0, 0]
    curve(ax, "bits_before", "Before rounding")
    curve(ax, "bits_after", "Stored after rounding")
    ax.set(title="Matrix representation size", ylabel="Total bit proxy (log scale)", yscale="log")
    ax = axes[0, 1]
    curve(ax, "local_error", "Local rounding perturbation")
    curve(ax, "decrement_after", "Newton decrement after rounding")
    ax.axhline(1/32, color="tab:blue", linestyle="--", label="Rounding limit 1/32")
    ax.axhline(1/16, color="tab:orange", linestyle=":", label="Decrement limit 1/16")
    ax.set(title="Exact checks; approximate display", ylabel="Local norm (log scale)", yscale="log")
    ax = axes[1, 0]
    curve(ax, "objective_gap_before", "Before rounding")
    curve(ax, "objective_gap_after", "After rounding")
    ax.axhline(float(sp.Rational(summary["tolerance"])), color="gray", linestyle="--", label="Requested absolute gap")
    ax.set(title="Primal objective minus known optimum", ylabel="Objective error (log scale)", yscale="log")
    ax = axes[1, 1]
    prof = next((p for p in summary["passes"] if p["mode"] == "profile"), None)
    if prof:
        times = profile_stage_times(prof["profile_functions"])
        total = times.get("solve", prof["wall_seconds"])
        newton, rounding, cf = (times.get(k, 0.) for k in ("newton_step", "round_iterate", "diophantine"))
        labels = ["Newton steps", "Continued fractions", "Other rounding work", "Other solver work"]
        values = [newton, cf, max(0., rounding-cf), max(0., total-newton-rounding)]
        bars = ax.barh(labels[::-1], [100*v/total for v in values[::-1]], color=["#999999", "#55a868", "#c44e52", "#4c72b0"])
        ax.bar_label(bars, fmt="%.1f%%", padding=3)
        ax.set(title="Separate cProfile pass (includes overhead)", xlabel="Percent of profiled solve", xlim=(0, 100))
    else:
        ax.text(.5, .5, "No cProfile pass requested", ha="center", transform=ax.transAxes)
    for ax in (axes[0, 0], axes[0, 1], axes[1, 0]):
        ax.set_xlabel("Completed short-step iteration")
        ax.legend(fontsize=8)
        ax.grid(alpha=.2)
    audited = next(p for p in summary["passes"] if p["mode"] == "audit")
    fig.suptitle(f"{summary['case']} | rounding {summary['options']['rounding']} | audit: {audited['status']}\n"
                 "Bit proxy is not RAM; rounding perturbation is not error to the optimizer.", fontsize=11)
    fig.savefig(folder / "rounding.png", dpi=160)
    fig.savefig(folder / "rounding.svg")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", nargs="+", default=["sqrt2", "rotated_sos_6", "quartic_n3_k0"])
    parser.add_argument("--digits", type=int, default=6)
    parser.add_argument("--stages", nargs="+", choices=["baseline", "profile", "audit"], default=["baseline", "profile", "audit"])
    parser.add_argument("--repeats", type=int, default=1, help="Number of unprofiled baseline repetitions")
    parser.add_argument("--max-seconds", type=float, default=180, help="Cooperative limit per pass, including instrumentation overhead")
    parser.add_argument("--max-iterations", type=int, default=20000)
    parser.add_argument("--max-entry-bits", type=int, default=20000)
    parser.add_argument("--no-rounding", action="store_true")
    parser.add_argument("--no-plots", action="store_true")
    parser.add_argument("--output", type=Path, default=Path("benchmarks/scratch/profiling"))
    args = parser.parse_args()
    if args.digits < 1 or args.repeats < 1:
        parser.error("digits and repeats must be positive")
    options = SolverOptions(max_seconds=args.max_seconds, max_iterations=args.max_iterations,
                            max_entry_bits=args.max_entry_bits, rounding=not args.no_rounding)
    tolerance = sp.Rational(1, 10**args.digits)
    summaries = []
    for name in args.cases:
        case = make_case(name)
        folder = args.output / f"{name}-{'unrounded' if args.no_rounding else 'rounded'}"
        if (folder / "summary.json").exists():
            parser.error(f"Existing results at {folder}; use a new --output directory")
        geometry = solver.Geometry(case.problem)
        summary = {"format": "sdp-ipm-profile-v1", "case": name, "tolerance": str(tolerance),
                   "matrix_dimension": case.problem.n, "equality_count": len(case.problem.A),
                   "independent_equalities": len(geometry.A), "affine_dimension": len(geometry.basis),
                   "newton_system": "nullspace" if len(geometry.basis) < len(geometry.A) else "constraints",
                   "options": asdict(options), "python": sys.version, "sympy": sp.__version__,
                   "ground_types": GROUND_TYPES, "platform": platform.platform(),
                   "timing_scope": "solve only, includes Geometry; excludes imports, input construction, plotting and additional final audit",
                   "source_sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                                     for p in [Path(__file__).resolve(), *sorted((ROOT / 'src/sdp_ipm').glob('*.py'))]},
                   "passes": []}
        for mode in args.stages:
            for repetition in range(1, (args.repeats if mode == "baseline" else 1) + 1):
                print(f"{name}: {mode} {repetition} starting", flush=True)
                info = run_pass(case, tolerance, options, mode, folder, repetition)
                summary["passes"].append(info)
                (folder / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
                print(f"  {info['status']}: {info['wall_seconds']:.3f}s; {info['completed_iterations']} iterations", flush=True)
        hashes = {p["solution_sha256"] for p in summary["passes"] if p["status"] == "certified"}
        summary["successful_solutions_identical"] = len(hashes) == 1 if hashes else None
        (folder / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        if not args.no_plots and "audit" in args.stages:
            plot_case(folder, summary)
        summaries.append(summary)
    if any(p["status"] in ("error", "verification_failed") for s in summaries for p in s["passes"]):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
