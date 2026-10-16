"""Lossless single-block SDPA export and an optional SDPA-GMP CLI adapter.

See upstream sdpa_main.cpp, param.sdpa and example1.result:
https://github.com/nakatamaho/sdpa-gmp
No executable is bundled. Import/export tests do not substitute for a real run.
"""

from dataclasses import dataclass
from math import lcm
from pathlib import Path
import os
import re
import signal
import subprocess
import sys
from time import perf_counter

import sympy as sp

from .exact import rational


def _run_process(command, *, timeout, cwd=None):
    """Capture a CLI and stop its process group on POSIX timeout.

    GNU time and Macaulay2 launch solver children. Killing just the wrapper
    would leave a timed-out solver consuming resources in the background.
    """
    with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          text=True, cwd=cwd, start_new_session=(os.name == "posix")) as process:
        try:
            stdout, stderr = process.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            if os.name == "posix":
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            else:
                process.kill()
            stdout, stderr = process.communicate()
            raise subprocess.TimeoutExpired(command, timeout, output=stdout, stderr=stderr)
        return subprocess.CompletedProcess(command, process.returncode, stdout, stderr)


@dataclass(frozen=True)
class SDPAScaling:
    objective: int
    constraints: tuple[int, ...]


def write_sdpa(problem, path):
    """Write exact INTEGER data by clearing denominators, with reversible scales.

    SDPA's dual is max F0:Y, Fi:Y=ci. Use F0=-a*C, Fi=-s_i*A_i,
    ci=-s_i*b_i to encode our minimization. Its yMat is our X; its xVec
    maps to our y via y_i=s_i*xVec_i/a. No float or decimal truncation.
    """
    scale = lcm(*(int(v.q) for v in problem.C))
    rows = tuple(lcm(*(int(v.q) for v in a), int(b.q)) for a, b in zip(problem.A, problem.b))
    lines = [str(len(rows)), "1", str(problem.n),
             " ".join(str(-s*b) for s, b in zip(rows, problem.b))]
    matrices = [-scale * problem.C] + [-s*a for s, a in zip(rows, problem.A)]
    for k, a in enumerate(matrices):
        for i in range(problem.n):
            for j in range(i, problem.n):
                if a[i, j]:
                    lines.append(f"{k} 1 {i+1} {j+1} {a[i,j]}")
    Path(path).write_text("\n".join(lines) + "\n", encoding="ascii")
    return SDPAScaling(scale, rows)


def _block(text, name):
    found = re.search(r"\b" + re.escape(name) + r"\s*=\s*\{", text)
    if found is None:
        raise ValueError(f"SDPA result has no {name}")
    start, depth = found.end() - 1, 0
    for pos in range(start, len(text)):
        depth += (text[pos] == "{") - (text[pos] == "}")
        if depth == 0:
            return text[start:pos+1]
    raise ValueError(f"Unclosed {name} in SDPA result")


def parse_sdpa_result(text, n, m, scaling):
    """Parse finite decimal output as exact rationals (never through float)."""
    def numbers(name):
        block = _block(text, name)
        tokens = re.sub(r"[{},]", " ", block).split()
        return [rational(t.replace("D", "E").replace("d", "e")) for t in tokens]
    values, dual = numbers("yMat"), numbers("xVec")
    if len(values) != n*n or len(dual) != m or len(scaling.constraints) != m:
        raise ValueError("SDPA output dimensions do not match the exported single block")
    X = sp.ImmutableMatrix(n, n, values)
    y = sp.ImmutableMatrix([v*s/scaling.objective for v, s in zip(dual, scaling.constraints)])
    if X != X.T:
        raise ValueError("SDPA output Gram matrix is not symmetric")
    return X, y


def parameter_text(digits, bits, *, gmp, lambda_star="1e4"):
    print_digits = (bits * 30103 + 99999) // 100000
    lam = rational(lambda_star)
    if lam <= 0:
        raise ValueError("lambda_star must be positive")
    # GMP/SDPA read decimal numbers, not p/q syntax. Require a decimal string.
    if not re.fullmatch(r"[+]?\d+(?:\.\d*)?(?:[eE][+-]?\d+)?", str(lambda_star)):
        raise ValueError("lambda_star must be a positive decimal string")
    settings = ["1000", f"1e-{digits}", str(lambda_star), "2", "-1e100", "1e100",
                "0.1", "0.3", "0.9", f"1e-{digits}"]
    labels = ["maxIteration", "epsilonStar", "lambdaStar", "omegaStar", "lowerBound",
              "upperBound", "betaStar", "betaBar", "gammaStar", "epsilonDash"]
    if gmp:
        settings += [str(bits)] + [f"%+.{print_digits}Fe"] * 4
        labels += ["precision"]
    else:
        settings += ["%+.17e"] * 4
    labels += ["xPrint", "XPrint", "YPrint", "infPrint"]
    # The upstream fscanf("%s %*[^\\n]") skips across newlines if the format
    # stands alone. A label on EACH line is essential to avoid dropped settings!
    return "".join(f"{value} {label}\n" for value, label in zip(settings, labels))


def run_sdpa(problem, executable, directory, *, digits=50, timeout=300, gmp=True,
             settings_digits=None, lambda_star="1e4"):
    if isinstance(digits, bool) or not isinstance(digits, int) or digits <= 0:
        raise ValueError("digits must be a positive integer")
    if settings_digits is None:
        settings_digits = digits
    if isinstance(settings_digits, bool) or not isinstance(settings_digits, int) or settings_digits <= 0:
        raise ValueError("settings_digits must be a positive integer")
    directory = Path(directory).resolve()
    directory.mkdir(parents=True, exist_ok=True)
    data, output, parameters = (directory / name for name in ("problem.dat-s", "result.txt", "param.sdpa"))
    scaling = write_sdpa(problem, data)
    # Input precision must also represent the integer-scaled data, not only the
    # requested output digits. Add guard bits and print enough digits to audit.
    input_bits = max(abs(int(v)).bit_length() for v in
                     [-scaling.objective*x for x in problem.C] +
                     [s*x for s, a in zip(scaling.constraints, problem.A) for x in a] +
                     [s*b for s, b in zip(scaling.constraints, problem.b)])
    bits = max(256, input_bits + 4*max(digits, settings_digits) + 128)
    parameters.write_text(parameter_text(settings_digits, bits, gmp=gmp, lambda_star=lambda_star), encoding="ascii")
    command = [str(executable), "-ds", str(data), "-o", str(output), "-p", str(parameters)]
    memory_file = directory / "peak-rss-kib.txt"
    timed_command = command
    if sys.platform.startswith("linux") and Path("/usr/bin/time").exists():
        # Measuring Python's RUSAGE_CHILDREN would include its pre-exec fork
        # footprint. GNU time execs first, then measures the native solver child.
        memory_file.unlink(missing_ok=True)
        timed_command = ["/usr/bin/time", "-f", "%M", "-o", str(memory_file)] + command
    # Some SDPA versions exit zero even on input errors. Never reuse a result
    # from an earlier run in the same output directory.
    output.unlink(missing_ok=True)
    started = perf_counter()
    try:
        process = _run_process(timed_command, timeout=timeout, cwd=directory)
    except subprocess.TimeoutExpired as exc:
        (directory / "stdout.txt").write_text(exc.stdout or "", encoding="utf-8")
        (directory / "stderr.txt").write_text(exc.stderr or "", encoding="utf-8")
        raise
    elapsed = perf_counter() - started
    child_rss = None
    if timed_command is not command and memory_file.exists():
        values = memory_file.read_text().splitlines()
        child_rss = int(values[-1]) * 1024
    (directory / "stdout.txt").write_text(process.stdout, encoding="utf-8")
    (directory / "stderr.txt").write_text(process.stderr, encoding="utf-8")
    if process.returncode or not output.exists():
        raise RuntimeError(f"SDPA process failed with exit {process.returncode}; see {directory}")
    text = output.read_text(encoding="utf-8")
    X, y = parse_sdpa_result(text, problem.n, len(problem.A), scaling)
    status = re.search(r"phase\.value\s*=\s*(\w+)", text)
    return X, y, {"status": status.group(1) if status else "unknown", "seconds": elapsed,
                  "precision_bits": bits if gmp else 53, "command": command,
                  "raw_output": str(output), "reported_tolerance": f"1e-{settings_digits}",
                  "lambda_star": str(lambda_star), "child_peak_rss_bytes": child_rss}


def run_sdpa_gmp(problem, executable, directory, *, digits=50, timeout=300):
    return run_sdpa(problem, executable, directory, digits=digits, timeout=timeout, gmp=True)
