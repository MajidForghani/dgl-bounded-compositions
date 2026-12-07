"""Summarize the fixed-bound, buffered and reliability experiments."""
import json
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent / "data"


def batch_times(data):
    return [x["batch_ns"] / x["solves"] for x in data]


def paired(a, b):
    return [x / y for x, y in zip(batch_times(a), batch_times(b))]


def format_stats(values, places=2):
    return f"{median(values):.{places}f} [{min(values):.{places}f}, {max(values):.{places}f}]"


def tables():
    d = json.loads((ROOT / "supplement.json").read_text(encoding="utf-8"))
    sweep_rows = []
    prev = ""
    for case in d["sweeps"]:
        family = case["family"]
        t, u = case["traversal"], case["sparse"]
        if prev and family != prev:
            sweep_rows.append(r"\addlinespace")
        sweep_rows.append(" & ".join([
            family.capitalize() if family != prev else "",
            str(case["demand"]), f"{case['solutions']:,}",
            format_stats(paired(t["q"], t["dgl"])),
            format_stats(paired(u["q"], u["dgl"])),
            format_stats(paired(u["q_buffered"], u["q"])),
        ]) + r" \\")
        prev = family
    network_rows = []
    names = {"dgl": r"\dgl{}", "q": "Algorithm~Q", "q_buffered": "Buffered Algorithm~Q"}
    for method, samples in d["network"]["samples"].items():
        network_rows.append(" & ".join([
            names[method],
            format_stats([r["generator_ns"] / 1e6 for r in samples], 1),
            format_stats([r["end_to_end_ns"] / 1e6 for r in samples], 1),
        ]) + r" \\")
    full = json.loads((ROOT / "buffer_corpus.json").read_text(encoding="utf-8"))["samples"]
    assert len(full) == 115
    overhead = [median(paired(x["q_buffered"], x["q"])) for x in full.values()]
    speedup = [median(paired(x["q_buffered"], x["dgl"])) for x in full.values()]
    return "\n".join(sweep_rows), "\n".join(network_rows), overhead, speedup


if __name__ == "__main__":
    sweep, network, overhead, speedup = tables()
    print(sweep)
    print(network)
    print("Buffered / direct Q:", format_stats(overhead), "above one:", sum(r > 1 for r in overhead))
    print("Buffered Q / DGL:", format_stats(speedup), "above one:", sum(r > 1 for r in speedup))
