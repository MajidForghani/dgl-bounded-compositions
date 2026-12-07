"""Build and run a fresh bounded-composition benchmark. See README.md."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import csv
import json
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import sys
from time import perf_counter_ns

from generators import METHODS


CAP = 100_000
SEED = 20261204
FAMILIES = ("binary_edges", "uniform_edges", "heterogeneous_middle",
            "uniform_middle", "interspersed_zeros", "wide_bounds", "degenerate")
MODES = ("traversal", "sparse_updates")


def count_solutions(bounds, demand, cap):
    """Count by coefficient DP, capped at cap+1, using complement symmetry."""
    total = sum(bounds)
    if demand > total:
        return 0
    target = min(demand, total - demand)
    coefficients = [1] + [0] * target
    for bound in bounds:
        if bound == 0:
            continue
        next_row = [0] * (target + 1)
        window = 0
        for j in range(target + 1):
            window += coefficients[j]
            if j > bound:
                window -= coefficients[j - bound - 1]
            next_row[j] = min(cap + 1, window)
        coefficients = next_row
    return coefficients[target]


def make_corpus():
    rng = random.Random(SEED)
    selected = []
    rejected = Counter()
    for dim in (48, 73, 111, 168, 239, 370):
        for deficit in (1, 2, 3):
            for capacity, family in ((1, "binary_edges"), (5, "uniform_edges")):
                bounds = [capacity] * dim
                selected.extend((family, bounds, d) for d in (deficit, sum(bounds) - deficit))

    for dim in (6, 8, 10, 12, 14, 16):
        for _ in range(5):
            bounds = [rng.randrange(1, 9) for _ in range(dim)]
            selected.append(("heterogeneous_middle", bounds, sum(bounds) // 2))
            punctured = bounds.copy()
            for _ in range(dim):
                punctured.insert(rng.randrange(len(punctured) + 1), 0)
            selected.append(("interspersed_zeros", punctured, sum(bounds) // 3))
        for capacity in (2, 3, 4, 6):
            bounds = [capacity] * dim
            selected.append(("uniform_middle", bounds, sum(bounds) // 2))

    for dim in (5, 12, 29, 61, 127, 241):
        bounds = [rng.randrange(10**6, 10**9) for _ in range(dim)]
        for distance in (1, 3):
            selected.extend(("wide_bounds", bounds, d)
                            for d in (distance, sum(bounds) - distance))
    selected += [("degenerate", list(bounds), d)
                 for bounds, d in [((0, 0), 0), ((0, 0), 1), ((0, 8, 0), 4),
                                   ((2, 5, 1), 0), ((2, 5, 1), 8), ((2, 5, 1), 9)]]
    corpus = []
    for family, bounds, d in selected:
        count = count_solutions(bounds, d, CAP)
        if count > CAP:
            rejected[family] += 1
            continue
        case_id = f"{family}-{1 + len(corpus):03}"
        corpus.append(dict(id=case_id, family=family, bounds=bounds, demand=d, expected=count))
    return corpus, dict(sorted(rejected.items()))


def audit(method, bounds, demand, case=None, expected=None):
    """Untimed order/invariant check with exact snapshots and SHA-256."""
    digest = sha256()
    pending = Counter()
    current = [0] * len(bounds)
    previous = tuple(current)
    count = changes = minimum = tail = 0

    def change(i, delta):
        nonlocal tail
        current[i] += delta
        pending[i] += 1
        tail += 1

    for vector in METHODS[method](bounds, demand, change):
        snapshot = tuple(vector)
        if expected is not None and (count >= len(expected) or snapshot != expected[count]):
            raise ValueError(f"{case}: {method} disagrees with Cartesian product")
        if list(vector) != current or sum(vector) != demand:
            raise ValueError(f"{case}: {method} generated an invalid vector or callback")
        if any(x < 0 or x > bound for x, bound in zip(vector, bounds)):
            raise ValueError(f"{case}: {method} exceeded a bound")
        if count and snapshot <= previous:
            raise ValueError(f"{case}: {method} violated strict increasing order")
        changed = {i for i, (x, y) in enumerate(zip(previous, snapshot)) if x != y}
        if method == "dgl" and (set(pending) != changed or tail != len(changed)):
            raise ValueError(f"{case}: DGL emitted a redundant or missing callback")
        changes += tail
        minimum += len(changed)
        tail = 0
        pending.clear()
        digest.update((repr(snapshot) + "\n").encode("ascii"))
        previous = snapshot
        count += 1
    if method == "dgl" and tail:
        raise ValueError(f"{case}: DGL reported changes after its last visit")
    if expected is not None and count != len(expected):
        raise ValueError(f"{case}: {method} missed a solution")
    return dict(count=count, digest=digest.hexdigest(), changes=changes,
                minimum=minimum, terminal_changes=tail)


def run_self_test():
    cases = vectors = 0
    for dim in range(1, 6):
        for bounds in product(range(3), repeat=dim):
            by_demand = [[] for _ in range(sum(bounds) + 2)]
            for vector in product(*(range(m + 1) for m in bounds)):
                by_demand[sum(vector)].append(vector)
            for d, expected in enumerate(by_demand):
                if count_solutions(bounds, d, CAP) != len(expected):
                    raise ValueError("The independent counting oracle disagrees with the product")
                for method in METHODS:
                    audit(method, bounds, d, bounds, expected)
                cases += 1
                vectors += len(expected)
    print(f"Passed {cases} exhaustive bounded-sum instances and {vectors} vectors per method.")


def make_consumer(matrix):
    registers = [0] * 61

    def change(i, delta):
        for row in matrix[i]:
            registers[row] += delta

    return change


def time_method(method, mode, case, repeats, batch_ms):
    enumerate_solutions = METHODS[method]
    bounds, demand = case["bounds"], case["demand"]
    # Build fixed incidence lists before timing. Each solve starts with zero row loads.
    matrix = [tuple((11 * i + 13 * j) % 61 for j in range(1 + i % 8))
              for i in range(len(bounds))] if mode == "sparse_updates" else None
    times = []
    batches = []
    for _ in range(repeats):
        solves = 0
        start = perf_counter_ns()
        while True:
            callback = make_consumer(matrix) if matrix is not None else None
            count = 0
            for _ in enumerate_solutions(bounds, demand, callback):
                count += 1
            solves += 1
            elapsed = perf_counter_ns() - start
            if count != case["expected"]:
                raise ValueError(f"{case['id']}: {method} counted {count} solutions")
            if elapsed >= 1_000_000 * batch_ms or solves == 256:
                break
        batches.append(solves)
        times.append(round(elapsed / solves))
    return dict(samples_ns=times, solves_per_batch=batches, median_ns=statistics.median(times))


def worker(method, mode, repeats, batch_ms):
    case = json.load(sys.stdin)
    if mode == "audit":
        result = audit(method, case["bounds"], case["demand"], case["id"])
    else:
        result = time_method(method, mode, case, repeats, batch_ms)
    print(json.dumps(result))


def run_job(case, method, mode, args):
    try:
        command = [sys.executable, str(Path(__file__).resolve()), "_worker", method, mode,
                   str(args.repeats), str(args.batch_ms)]
        run = subprocess.run(command, input=json.dumps(case), capture_output=True,
                             encoding="utf-8", timeout=args.timeout, check=False)
    except subprocess.TimeoutExpired:
        return {"status": "timeout"}
    if run.returncode:
        return {"status": "error", "detail": run.stderr[-4000:]}
    return {"status": "ok", **json.loads(run.stdout)}


def save_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def run_benchmark(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=False)
    cases, rejected = make_corpus()
    if args.profile == "smoke":
        cases = [next(c for c in cases if c["family"] == f) for f in FAMILIES]
    save_json(out / "instances.json", cases)
    save_json(out / "manifest.json", dict(
        profile=args.profile, seed=SEED, solution_cap=CAP, rejected_over_cap=rejected,
        repeats=args.repeats, batch_ms=args.batch_ms, timeout_seconds=args.timeout,
        python=sys.version, executable=sys.executable, platform=platform.platform(),
        processor=platform.processor(), cpu_count=os.cpu_count(),
        code_sha256={name: sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                     for name in ("benchmark.py", "generators.py")},
    ))
    fields = ["id", "family", "expected", "method", "mode", "status", "count", "digest",
              "changes", "minimum", "terminal_changes", "median_ns", "samples_ns",
              "solves_per_batch", "detail"]
    rng = random.Random(SEED + 1)
    counts = Counter()
    with (out / "results.csv").open("w", encoding="utf-8", newline="") as file:
        results = csv.DictWriter(file, fieldnames=fields)
        results.writeheader()
        for pos, case in enumerate(cases, 1):
            base = {key: case[key] for key in ("id", "family", "expected")}
            audited = {method: run_job(case, method, "audit", args) for method in METHODS}
            valid = [r for r in audited.values()
                     if r["status"] == "ok" and r["count"] == case["expected"]]
            signatures = {(r["count"], r["digest"]) for r in valid}
            for method, result in audited.items():
                if result["status"] == "ok" and (len(signatures) != 1 or result not in valid):
                    result["status"] = "mismatch"
                results.writerow(dict(base, method=method, mode="audit", **result))
                counts[result["status"]] += 1
            jobs = list(product(METHODS, MODES))
            rng.shuffle(jobs)
            for method, mode in jobs:
                result = (run_job(case, method, mode, args) if audited[method]["status"] == "ok"
                          else {"status": "audit_" + audited[method]["status"]})
                results.writerow(dict(base, method=method, mode=mode, **result))
                counts[result["status"]] += 1
            file.flush()
            print(f"[{pos}/{len(cases)}] {case['id']} ({case['expected']:,} solutions)", flush=True)
    save_json(out / "status_counts.json", dict(counts))
    summarize(out)
    print(f"Results written to {out.resolve()}")
    if any(status not in ("ok", "timeout", "audit_timeout") for status in counts):
        return 1
    return 0


def summarize(directory):
    with (directory / "results.csv").open(encoding="utf-8", newline="") as file:
        rows = list(csv.DictReader(file))
    by_run = {(r["id"], r["mode"], r["method"]): r for r in rows}
    values = []
    for mode in ("audit", *MODES):
        for family in FAMILIES:
            ids = sorted({r["id"] for r in rows if r["family"] == family and r["mode"] == mode})
            if not ids:
                continue
            for baseline in ("q", "fb2015"):
                pairs = [(by_run.get((i, mode, "dgl")), by_run.get((i, mode, baseline))) for i in ids]
                complete = [(new, old) for new, old in pairs if new and old
                            and new["status"] == old["status"] == "ok"]
                metric = "changes" if mode == "audit" else "median_ns"
                ratios = [float(Fraction(old[metric]) / Fraction(new[metric]))
                          for new, old in complete if Fraction(new[metric]) > 0]
                values.append(dict(
                    family=family, mode=mode, baseline=baseline, instances=len(ids),
                    completed_dgl=sum(bool(new and new["status"] == "ok") for new, _ in pairs),
                    completed_baseline=sum(bool(old and old["status"] == "ok") for _, old in pairs),
                    paired=len(complete), ratios=len(ratios),
                    median_baseline_over_dgl=statistics.median(ratios) if ratios else "",
                ))
    if values:
        with (directory / "summary.csv").open("w", encoding="utf-8", newline="") as file:
            table = csv.DictWriter(file, fieldnames=list(values[0]))
            table.writeheader()
            table.writerows(values)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("self-test")
    bench = sub.add_parser("run")
    bench.add_argument("--profile", choices=("smoke", "paper"), default="paper")
    bench.add_argument("--out", required=True)
    bench.add_argument("--repeats", type=int, default=3)
    bench.add_argument("--batch-ms", type=int, default=60)
    bench.add_argument("--timeout", type=float, default=90)
    args = parser.parse_args()
    if args.action == "self-test":
        run_self_test()
        return 0
    if args.repeats <= 0 or args.batch_ms <= 0 or args.timeout <= 0:
        parser.error("repeats, batch-ms, and timeout must all be positive")
    return run_benchmark(args)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "_worker":
        _, _, method, mode, repeats, batch_ms = sys.argv
        worker(method, mode, int(repeats), int(batch_ms))
    else:
        sys.exit(main())
