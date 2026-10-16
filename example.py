"""Run with: python example.py --digits 30 --case sqrt2"""

import argparse

from sdp_ipm import solve
from sdp_ipm.instances import suite
from sdp_ipm.sos import large_coefficient_case, rotated_large_coefficient_case, gram_polynomial
from sdp_ipm.serialization import write_certificate


def main():
    cases = {case.name: case for case in suite() +
             [factory(k) for factory in (large_coefficient_case, rotated_large_coefficient_case)
              for k in (0, 6, 12, 20)]}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=cases, default="sqrt2")
    parser.add_argument("--digits", type=int, default=20)
    parser.add_argument("--certificate", help="Save a portable exact primal-dual certificate as JSON")
    args = parser.parse_args()
    if args.digits <= 0:
        parser.error("digits must be positive")
    case = cases[args.case]
    result = solve(case.problem, f"1e-{args.digits}")
    print(case.description)
    print("Objective:", result.objective.evalf(args.digits + 5))
    print("Exact certified gap <= requested tolerance:", result.certificate.valid)
    print("Gap (display only):", result.gap.evalf(6))
    print("Iterations:", result.iterations)
    print("Seconds:", round(result.elapsed_seconds, 3))
    print("Maximum stored iterate bits:", result.max_stored_iterate_bits)
    if hasattr(case, "polynomial"):
        print("Exact SOS polynomial identity:", gram_polynomial(result.X, case.monomials) == case.polynomial)
    if args.certificate:
        write_certificate(args.certificate, case.problem, result.X, result.y, f"1e-{args.digits}")
        print("Certificate saved:", args.certificate)


if __name__ == "__main__":
    main()
