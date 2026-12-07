"""Check the archived network boundaries against cuts on sampled capacity states."""
from itertools import product
import json
from pathlib import Path
from random import Random

from supplement import layer_network, probability


def main():
    data = Path(__file__).resolve().parent / "data" / "supplement.json"
    network = json.loads(data.read_text(encoding="utf-8"))["network"]
    arcs, paths, caps, cuts = layer_network()
    assert network["arcs"] == [list(a) for a in arcs]
    assert network["paths"] == [list(p) for p in paths] and network["capacities"] == caps
    boundary = [tuple(row) for row in network["boundary"]]
    demand = network["demand"]

    def success(state):
        return all(sum(state[i] for i in crossing) >= demand for crossing, _ in cuts)

    assert len(boundary) == len(set(boundary)) == network["boundary_count"]
    for point in boundary:
        assert success(point)
        for i, value in enumerate(point):
            if value:
                lower = point[:i] + (value - 1,) + point[i+1:]
                assert not success(lower)
    rng = Random(20261207)
    for _ in range(2_000):
        state = tuple(rng.randrange(c + 1) for c in caps)
        covered = any(all(a <= b for a, b in zip(point, state)) for point in boundary)
        assert covered == success(state)

    small = [(1, 0, 2), (0, 2, 1), (1, 1, 0)]
    explicit = sum(any(all(a <= b for a, b in zip(point, state)) for point in small)
                   for state in product(range(3), repeat=3))
    assert probability(small, [2, 2, 2]) * 27 == explicit
    assert str(probability(boundary, caps)) == network["reliability"]
    print("Boundary minimality, 2,000 sampled cut tests and the probability count verified.")


if __name__ == "__main__":
    main()
