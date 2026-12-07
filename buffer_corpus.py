"""Compare the sparse-update implementations on the original 115 instances."""
import argparse
import json
from pathlib import Path
import platform
import sys

from supplement import METHODS, REPEATS, sample, sweep_solver


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    path = Path(__file__).resolve().parent / "data" / "paper" / "instances.json"
    instances = json.loads(path.read_text(encoding="utf-8"))
    results = {}
    for j, case in enumerate(instances):
        solvers = {name: sweep_solver(case["bounds"], case["demand"], "sparse", method)
                   for name, method in METHODS.items()}
        results[case["id"]] = sample(solvers, case["expected"], j)
        print(case["id"], flush=True)
    data = {"environment": {"python": sys.version, "platform": platform.platform()},
            "repetitions": REPEATS, "samples": results}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
