from collections import defaultdict
from fractions import Fraction
import argparse
from pathlib import Path

from analyze import DATA, read_rows

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

methods = ("dgl", "q", "fb2015")
modes = ("traversal", "sparse_updates")
def plot(output):
    timing = defaultdict(dict)
    for row in read_rows(DATA / "results.csv"):
        if row["mode"] in modes:
            assert row["status"] == "ok"
            case = timing[row["mode"], row["id"]]
            assert row["method"] not in case
            case[row["method"]] = Fraction(row["median_ns"])
    fig, axes = plt.subplots(1, 2, sharex=True, sharey=True, figsize=(7.5, 2.85))
    styles = [
        ("DGL", "#00667d", "-"),
        ("Algorithm Q", "#a14800", (0, (5, 2))),
        ("FB15", "#675080", ":"),
    ]
    for ax, mode, title in zip(axes, modes, ["(a) Plain traversal", "(b) Sparse updates"]):
        cases = [row for (w, _), row in timing.items() if w == mode]
        assert len(cases) == 115 and all(set(c) == set(methods) and min(c.values()) > 0 for c in cases)
        for m, (label, color, line) in zip(methods, styles):
            ratios = sorted(c[m] / min(c.values()) for c in cases)
            assert ratios[-1] < 192
            xs = [1, *ratios, 192]
            ys = [0, *(100*j / len(cases) for j in range(1, len(cases)+1)), 100]
            ax.step(xs, ys, where="post", label=label, color=color, ls=line, lw=1.8)
            print(mode, m, [sum(r <= t for r in ratios) for t in [1, Fraction(5,4), 2, 4]])
        ax.set_title(title, loc="left", fontsize=10, fontweight="bold", pad=9)
        ax.set_xscale("log", base=2)
        ax.set_xticks([1, 2, 4, 8, 16, 32, 64, 128], labels=[1, 2, 4, 8, 16, 32, 64, 128])
        ax.set_xlim(1, 192)
        ax.set_ylim(0, 104)
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.yaxis.set_major_formatter(PercentFormatter(100))
        ax.grid(axis="both", color="#dedfe2", linewidth=0.55)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#555555")
        ax.tick_params(labelsize=8)
    axes[0].set_ylabel("Share of instances", fontsize=9)
    fig.supxlabel(r"Factor $\tau$ of the fastest runtime (log scale)", fontsize=9, y=0.16)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=9,
               bbox_to_anchor=(0.5, 0.01))
    fig.subplots_adjust(left=.083, right=.986, bottom=.30, top=.87, wspace=.14)
    fig.savefig(output)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Regenerate the paper's performance profiles.")
    parser.add_argument("--out", type=Path, default=Path("performance_profiles.pdf"))
    plot(parser.parse_args().out)
