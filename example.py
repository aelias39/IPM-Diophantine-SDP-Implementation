"""Run with: python example.py --digits 30 --case sqrt2"""

import argparse

from sdp_ipm import solve
from sdp_ipm.instances import suite


def main():
    cases = {case.name: case for case in suite()}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=cases, default="sqrt2")
    parser.add_argument("--digits", type=int, default=20)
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


if __name__ == "__main__":
    main()
