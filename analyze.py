"""Verify the paper benchmark archive and report the published summaries."""

import argparse
from collections import Counter
import csv
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

from benchmark import FAMILIES, MODES, make_corpus, summarize
from generators import METHODS

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data" / "paper"


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def read_json(name):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify():
    instances = read_json("instances.json")
    manifest = read_json("manifest.json")
    require(make_corpus() == (instances, manifest["rejected_over_cap"]), "Corpus mismatch")
    for name, digest in manifest["code_sha256"].items():
        require(sha256((ROOT / name).read_bytes()).hexdigest() == digest, f"Source mismatch: {name}")

    recorded = read_rows(DATA / "results.csv")
    rows = {(r["id"], r["method"], r["mode"]): r for r in recorded}
    keys = set(product((case["id"] for case in instances), METHODS, ("audit", *MODES)))
    require(len(recorded) == len(rows) and rows.keys() == keys, "Missing or duplicate jobs")
    require(Counter(row["status"] for row in recorded) == read_json("status_counts.json"),
            "Status totals mismatch")

    for case in instances:
        key = case["id"]
        expected = case["expected"]
        entries = [rows[key, m, "audit"] for m in METHODS]
        require(len({(r["digest"], r["minimum"]) for r in entries}) == 1, f"Disagreement: {key}")
        for m in METHODS:
            entry = rows[key, m, "audit"]
            require(entry["status"] == "ok" and int(entry["count"]) == expected
                    and len(entry["digest"]) == 64, f"Invalid audit: {key}, {m}")
            require(int(entry["changes"]) >= int(entry["minimum"]), f"Invalid minimum: {key}, {m}")
            if m == "dgl":
                require(entry["changes"] == entry["minimum"] and entry["terminal_changes"] == "0",
                        f"DGL update mismatch: {key}")
            for mode in MODES:
                run = rows[key, m, mode]
                samples = json.loads(run["samples_ns"])
                batches = json.loads(run["solves_per_batch"])
                require(run["status"] == "ok" and int(run["expected"]) == expected
                        and len(samples) == len(batches) == manifest["repeats"]
                        and min(samples) > 0 and all(1 <= n <= 256 for n in batches)
                        and median(samples) == Fraction(run["median_ns"]),
                        f"Invalid timing record: {key}, {m}, {mode}")

    with TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        (tmp_path / "results.csv").write_bytes((DATA / "results.csv").read_bytes())
        summarize(tmp_path)
        require(read_rows(tmp_path / "summary.csv") == read_rows(DATA / "summary.csv"),
                "Summary mismatch")

    print(f"{len(recorded):,} jobs verified across {len(instances)} instances.")
    print(f"{sum(case['expected'] for case in instances):,} solutions per method.")
    return instances, rows


def print_results(instances, rows):
    print("\nMedian paired runtime ratios (DGL wins in parentheses)")
    for family in (*FAMILIES, "all"):
        cases = [c["id"] for c in instances if family in (c["family"], "all")]
        for mode in MODES:
            cells = []
            for baseline in ("q", "fb2015"):
                ratios = [Fraction(rows[i, baseline, mode]["median_ns"])
                          / Fraction(rows[i, "dgl", mode]["median_ns"]) for i in cases]
                cells.append(f"{baseline}: {float(median(ratios)):.2f} ({sum(v > 1 for v in ratios)})")
            print(f"{family} / {mode} / " + " / ".join(cells))

    print("\nCoordinate updates through the last visit / instances at minimum / terminal updates")
    for method in METHODS:
        audits = [rows[c["id"], method, "audit"] for c in instances]
        changes = sum(int(row["changes"]) for row in audits)
        optimal = sum(row["changes"] == row["minimum"] for row in audits)
        terminal = sum(int(row["terminal_changes"]) for row in audits)
        print(f"{method}: {changes:,} / {optimal} / {terminal:,}")


def replay(case, generator, check_minimum):
    weights = [1 + i % 8 for i in range(len(case["bounds"]))]
    count = cost = last_count = last_cost = minimum = 0

    def change(index, delta):
        nonlocal count, cost
        require(delta != 0, "Zero update")
        count += 1
        cost += weights[index]

    previous = (0,) * len(weights)
    for vector in generator(case["bounds"], case["demand"], change):
        last_count, last_cost = count, cost
        if check_minimum:
            minimum += sum(w for a, b, w in zip(previous, vector, weights) if a != b)
            previous = tuple(vector)
    require(not check_minimum or minimum == last_cost, f"Weighted minimum mismatch: {case['id']}")
    return last_count, last_cost, count - last_count, cost - last_cost


def verify_weighted(instances, rows):
    totals = Counter()
    for case in instances:
        family = case["family"]
        if family in ("uniform_middle", "heterogeneous_middle", "interspersed_zeros"):
            group = "middle"
        elif family == "degenerate":
            group = "boundary"
        else:
            group = "edge"
        for method, generator in METHODS.items():
            changes, additions, terminal, terminal_additions = replay(case, generator, method == "dgl")
            audit = rows[case["id"], method, "audit"]
            require((changes, terminal) == (int(audit["changes"]), int(audit["terminal_changes"])),
                    f"Replay count mismatch: {case['id']}, {method}")
            for category in ("all", group):
                totals[category, method, "weighted"] += additions
                totals[category, method, "unweighted"] += changes
                totals[category, method, "terminal"] += terminal_additions
    archived = {(r["group"], r["method"], r["measure"]): int(r["count"])
                for r in read_rows(DATA / "weighted_updates.csv")}
    require(totals == archived, "Weighted update totals mismatch")
    print("\nVerified the synthetic load additions through the last visit.")
    for method in METHODS:
        print(f"{method}: {totals['all', method, 'weighted']:,}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--weighted", action="store_true",
                        help="replay changes and verify the weighted addition totals")
    args = parser.parse_args()
    instances, rows = verify()
    print_results(instances, rows)
    if args.weighted:
        verify_weighted(instances, rows)


if __name__ == "__main__":
    main()
