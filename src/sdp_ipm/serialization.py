"""Portable JSON certificates with safe exact-rational parsing."""

import json
from pathlib import Path

from .certificate import verify_certificate
from .exact import rational
from .problem import SDPProblem


def write_certificate(path, problem, X, y, tolerance):
    def rows(a):
        return [[str(v) for v in row] for row in a.tolist()]
    data = {"format": "sdp-ipm-certificate-v1", "C": rows(problem.C),
            "A": [rows(a) for a in problem.A], "b": [str(v) for v in problem.b],
            "X0": rows(problem.X0), "X": rows(X), "y": [str(v) for v in y],
            "tolerance": str(rational(tolerance))}
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def check_certificate_file(path):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if data.get("format") != "sdp-ipm-certificate-v1":
        raise ValueError("Unknown certificate format")
    problem = SDPProblem(data["C"], data["A"], data["b"], data["X0"])
    return verify_certificate(problem, data["X"], data["y"], data["tolerance"])
