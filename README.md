# DGL bounded-composition enumeration

This repository accompanies *Lexicographic enumeration of bounded compositions
with a minimum number of coordinate updates* by **Majid Forghani-elahabad**.
It contains the Dual-Glide Lexicographic algorithm (DGL), the two comparison
implementations, and the data and scripts used to reproduce the computational
results.

The methods generate all integer vectors with a prescribed sum and a
nonnegative upper bound on each coordinate. The benchmark compares DGL,
Knuth's Algorithm Q, and the 2015 scan-and-refill method (FB15) on 115 instances
under plain traversal and a synthetic sparse-update workload.

## Reproduce the reported results

The benchmark and analysis use Python 3.9 or later and the standard library.
From the repository root, run

    python benchmark.py self-test
    python analyze.py
    python analyze.py --weighted

The self-test compares all three generators with exhaustive enumeration.
The analysis verifies the archived corpus, code hashes, audit records, timing
medians, and summary table. The weighted analysis additionally replays the
generators to verify the reported synthetic load additions, including the
weighted minimum attained by DGL on each instance. It takes longer than the
archive checks alone.

To regenerate the Dolan–Moré performance profiles from the archived timings,
use Python 3.10 or later and install the plotting dependency.

    python -m pip install -r requirements-plot.txt
    python plot_profiles.py

This writes `performance_profiles.pdf` in the working directory.
The figure used in the manuscript is in [figures](figures/).

## Run new benchmarks

    python benchmark.py run --profile smoke --out runs/smoke
    python benchmark.py run --profile paper --out runs/paper

The smoke profile runs one instance per family. The paper profile runs all
115 instances and defaults to three timing batches, a 60 ms target per batch
(up to 256 solves), and a 90 s limit per job. Output directories must be new.
Runtimes depend on the machine and Python environment. Solution counts,
ordered-sequence digests and update counts are deterministic.

The generator interface optionally calls `change(index, delta)` for each
nonzero change, using zero-based indices in the original coordinate order.
Each visit exposes a reusable vector. Copy it to keep a solution after the
next visit.

## Archived data

| File in `data/paper/` | Contents |
| --- | --- |
| `instances.json` | Ordered bounds, targets, families, and independently computed solution counts |
| `manifest.json` | Benchmark settings, environment, seed, cap, and source hashes. The executable is identified by basename. |
| `results.csv` | Per-job audits, sequence digests, counts, and timing batches |
| `summary.csv` | Family-level completion counts and median paired ratios |
| `status_counts.json` | Completion totals |
| `weighted_updates.csv` | Aggregate nonzero changes, weighted load additions through the last visit, and weighted additions during termination |

All 1,035 archived jobs completed. The timed runs include generator
initialization, traversal, and termination. The update totals used to compare
with the theoretical minimum run through the last visit, with any subsequent
changes recorded separately. In a paired ratio, the baseline's median runtime
is divided by DGL's median runtime. In the performance profiles, each runtime
is divided by the fastest runtime on that instance for the same workload.

## Citation

Majid Forghani-elahabad. *Lexicographic enumeration of bounded compositions
with a minimum number of coordinate updates*. Manuscript, 2026.
Citation metadata are available in [CITATION.cff](CITATION.cff).

The benchmark implementations of the two comparison methods follow Knuth's
Algorithm Q in *The Art of Computer Programming*, Vol. 4A, Section 7.2.1.3,
and Algorithm 1 of Forghani-elahabad and Bonani (2015).
[2015 paper](https://doi.org/10.5540/03.2015.003.02.0043)


## Follow-up experiments

From the repository root, summarize the archived timings and verify the
layered-network results:

```bash
python summarize_supplement.py
python verify_network.py
```

To rerun the fixed-bound demand sweeps, the layered-network experiment, and
the buffered Algorithm Q comparison:

```bash
python supplement.py --out runs/supplement.json
python buffer_corpus.py --out runs/buffer_corpus.json
```

The original follow-up results are in `data/supplement.json` and
`data/buffer_corpus.json`. The rerun commands write new results under `runs/`.
