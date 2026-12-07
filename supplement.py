"""Run the paired demand sweeps and the fixed layered-network benchmark."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import platform
from statistics import median
import sys
from time import perf_counter_ns

from benchmark import count_solutions, make_consumer
from generators import dgl, knuth_q


def buffered_q(bounds, demand, change, observe=None):
    pending = {}

    def collect(i, delta):
        pending[i] = pending.get(i, 0) + delta
        if observe is not None:
            observe(len(pending), sys.getsizeof(pending))

    for vector in knuth_q(bounds, demand, collect):
        for i, delta in pending.items():
            if delta:
                change(i, delta)
        pending.clear()
        yield vector


METHODS = {"dgl": dgl, "q": knuth_q, "q_buffered": buffered_q}
MODES = {"traversal": ("dgl", "q"), "sparse": tuple(METHODS)}
SWEEPS = {
    "binary": [1] * 16,
    "uniform": [3] * 8,
    "heterogeneous": [1, 3, 2, 4, 1, 2, 3, 4],
    "interspersed": [1, 0, 3, 2, 0, 4, 1, 0, 2, 3, 4],
}
DEPTHS = {
    "binary": (2, 4, 8),
    "uniform": (2, 5, 12),
    "heterogeneous": (2, 5, 10),
    "interspersed": (2, 5, 10),
}
REPEATS = 9


def audit(bounds, demand, expected):
    counts = {}
    for name, method in METHODS.items():
        state = [0] * len(bounds)
        prev = tuple(state)
        updates = Counter()
        peak_entries = peak_bytes = visits = 0

        def change(i, delta):
            state[i] += delta
            updates[i] += 1

        def observe(entries, size):
            nonlocal peak_entries, peak_bytes
            peak_entries = max(peak_entries, entries)
            peak_bytes = max(peak_bytes, size)

        args = (bounds, demand, change)
        if name == "q_buffered":
            args += (observe,)
        candidates = []
        through = 0
        for vector in method(*args):
            snapshot = tuple(vector)
            assert list(vector) == state and sum(vector) == demand
            assert all(0 <= x <= u for x, u in zip(vector, bounds))
            assert visits == 0 or prev < snapshot
            if name != "q":
                assert updates == Counter({i: 1 for i, (a, b) in enumerate(zip(prev, snapshot)) if a != b})
            through += sum(updates.values())
            updates.clear()
            prev = snapshot
            candidates.append(snapshot)
            visits += 1
        assert visits == expected
        if name == "dgl":
            reference = candidates
        else:
            assert reference == candidates
        counts[name] = {"through_visit": through, "after_last": sum(updates.values()),
                        "peak_buffer_entries": peak_entries, "peak_buffer_bytes": peak_bytes}
    return counts


def sweep_solver(bounds, demand, mode, method):
    matrix = [tuple((11 * i + 13 * j) % 61 for j in range(1 + i % 8))
              for i in range(len(bounds))] if mode == "sparse" else None

    def solve():
        change = make_consumer(matrix) if matrix is not None else None
        return sum(1 for _ in method(bounds, demand, change))

    return solve


def sample(solvers, expected, offset):
    names = list(solvers)
    for solve in solvers.values():
        assert solve() == expected
    samples = {name: [] for name in names}
    for rep in range(REPEATS):
        start_id = (rep + offset) % len(names)
        for name in names[start_id:] + names[:start_id]:
            repetitions = 0
            start = perf_counter_ns()
            while True:
                result = solvers[name]()
                elapsed = perf_counter_ns() - start
                assert result == expected
                repetitions += 1
                if elapsed >= 15_000_000 or repetitions >= 512:
                    break
            samples[name].append({"batch_ns": elapsed, "solves": repetitions})
    return samples


def layer_network():
    layers = [[0], [1, 2, 3], [4, 5], [6, 7], [8]]
    arcs = [(u, v) for left, right in zip(layers, layers[1:]) for u in left for v in right]
    path_sequences = [(0, *nodes, 8) for nodes in product(*layers[1:-1])]
    paths = [tuple(arcs.index(edge) for edge in zip(nodes, nodes[1:])) for nodes in path_sequences]
    capacity = [3] * len(arcs)
    cuts = []
    for flags in product((False, True), repeat=7):
        side = {0, *(i for i, flag in enumerate(flags, 1) if flag)}
        crossing = tuple(j for j, (u, v) in enumerate(arcs) if u in side and v not in side)
        cuts.append((crossing, sum(1 << a for a in crossing)))
    return arcs, paths, capacity, cuts


def probability(boundary, caps):
    """Count the union of upper orthants by disjoint slices of the integer grid."""
    @lru_cache(maxsize=None)
    def count(i, minima):
        if not minima:
            return 0
        if i == len(caps):
            return 1
        total = 0
        for level in range(caps[i] + 1):
            suffixes = {p[1:] for p in minima if p[0] <= level}
            total += count(i + 1, tuple(sorted(suffixes)))
        return total

    return Fraction(count(0, tuple(sorted(boundary))), product_size(caps))


def product_size(caps):
    result = 1
    for cap in caps:
        result *= cap + 1
    return result


def reliability(method, paths, caps, cuts, demand, clock=True):
    loads = [0] * len(caps)

    def change(i, delta):
        for a in paths[i]:
            loads[a] += delta

    bounds = [min(caps[a] for a in path) for path in paths]
    feasible = set()
    visits = feasible_visits = generator_ns = 0
    stream = iter(method(bounds, demand, change))
    while True:
        before = perf_counter_ns() if clock else 0
        vector = next(stream, None)
        if clock:
            generator_ns += perf_counter_ns() - before
        if vector is None:
            break
        visits += 1
        if all(x <= cap for x, cap in zip(loads, caps)):
            feasible_visits += 1
            feasible.add(tuple(loads))
    boundary = set()
    for state in feasible:
        tight = 0
        for crossing, mask in cuts:
            if sum(state[a] for a in crossing) == demand:
                tight |= mask
        positive = sum(1 << a for a, x in enumerate(state) if x)
        if tight & positive == positive:
            boundary.add(state)
    return generator_ns, visits, feasible_visits, len(feasible), boundary, probability(boundary, caps)


def network_benchmark():
    arcs, paths, caps, cuts = layer_network()
    demand = 5
    samples = {name: [] for name in METHODS}
    reference = None
    names = list(METHODS)
    for rep in range(REPEATS):
        j = rep % len(names)
        for name in names[j:] + names[:j]:
            start = perf_counter_ns()
            gen, visits, feasible, distinct, boundary, pr = reliability(METHODS[name], paths, caps, cuts, demand)
            end_to_end = perf_counter_ns() - start
            result = (visits, feasible, distinct, boundary, pr)
            if reference is None:
                reference = result
            assert result == reference
            samples[name].append({"generator_ns": gen, "end_to_end_ns": end_to_end})
    visits, feasible, distinct, boundary, pr = reference
    bounds = [min(caps[a] for a in path) for path in paths]
    assert visits == count_solutions(bounds, demand, 100_000)
    return {"arcs": arcs, "paths": paths, "capacities": caps, "demand": demand,
            "visits": visits, "feasible_visits": feasible, "distinct_feasible": distinct,
            "boundary_count": len(boundary), "boundary": sorted(boundary),
            "reliability": str(pr), "samples": samples}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    sweep = []
    for family, bounds in SWEEPS.items():
        capacity = sum(bounds)
        demands = sorted(set(DEPTHS[family]) | {capacity-d for d in DEPTHS[family]})
        for demand in demands:
            expected = count_solutions(bounds, demand, 100_000)
            assert 0 < expected <= 100_000
            result = {"family": family, "bounds": bounds, "demand": demand, "solutions": expected,
                      "audit": audit(bounds, demand, expected)}
            for mode, methods in MODES.items():
                solvers = {name: sweep_solver(bounds, demand, mode, METHODS[name]) for name in methods}
                result[mode] = sample(solvers, expected, len(sweep))
            sweep.append(result)
            print(f"{family} demand {demand}: {expected:,} solutions", flush=True)
    network = network_benchmark()
    data = {"environment": {"python": sys.version, "platform": platform.platform(),
                            "processor": platform.processor()},
            "repetitions": REPEATS, "sweeps": sweep, "network": network}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
