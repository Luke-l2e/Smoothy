#!/usr/bin/env python3
"""Draws the MAPE (mean absolute percentage error) against the truth for the test samples p1-p4, one figure
per sample group, laid out like the L1 figures of plot_tests.py.

MAPE = 100/n * sum over the n genomes (species) of the truth of |(truth - estimate) / truth|, in percent, the
same as `mape kmer` / `mape org` of compare_abundances.py. A genome a method misses counts 100 %, an
overestimate may exceed 100 %; false positives do not enter (they are in the L1). The value is computed from
the per-run tables genome_comparison.csv and species_comparison.csv, which list every truth genome (species)
with the estimate of each method, so runs compared before compare_abundances.py had MAPE need no rerun.

Writes <OUT>/plots/mape_<group>.png and .pdf. Each figure has three rows and two columns:

    rows    genome level, read share     naive / core topic model / FT topic model
            genome level, organism share naive / core topic model / FT topic model
            species level, read share    core topic model / FT topic model / Bracken
    columns perfect reads, err10 reads

The topic models are the weighted ones (consistency weight on, the default) or, with VARIANT `unweighted`,
the ones without it (written to mape_unweighted_<group>.png/.pdf); naive and Bracken are the strict
variants, as in the L1 figures. Point = mean over the seeds, whiskers = +- one standard deviation (p4 has one
seed, so none). The axis is linear from 0 to 100 %; it grows only if a value exceeds 100 %.

usage: python3 plot_mape.py OUT_DIR SAMPLES_DIR [VARIANT]    (e.g. data/projects/protozoa/tests
                                                              data/projects/protozoa/insilicoseq/samples)
       VARIANT: weighted (default) or unweighted
"""
import csv
import glob
import os
import statistics
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_style  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import PercentFormatter  # noqa: E402
from plot_tests_layout import ERRORS, GROUPS, METHODS, p4_label  # noqa: E402

OUT, SAMPLES = sys.argv[1], sys.argv[2]
VARIANT = sys.argv[3] if len(sys.argv) > 3 else "weighted"
if VARIANT not in ("weighted", "unweighted"):
    sys.exit("VARIANT must be weighted or unweighted, got " + VARIANT)
# Method of the figure (key of METHODS) -> its column prefix in the comparison tables.
COLUMN = {"naive": "naive", "weighted": VARIANT, "FT weighted": "FT " + VARIANT, "Bracken": "Bracken"}
PREFIX = "mape" if VARIANT == "weighted" else "mape_unweighted"
ROWS = [("genome", "read", "Genomebene, Read-Anteil", ["naive", "weighted", "FT weighted"]),
        ("genome", "org", "Genomebene, Organismen-Anteil", ["naive", "weighted", "FT weighted"]),
        ("species", "read", "Artebene, Read-Anteil", ["weighted", "FT weighted", "Bracken"])]


def read_table(path):
    """The content of a CSV file: a list of its rows, each a dict from column name to value."""
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter=";"))


def mape(table, truth_col, est_col):
    """MAPE in percent over the rows of a comparison table whose truth is above 0."""
    errors = [abs(float(row[truth_col]) - float(row[est_col])) / float(row[truth_col])
              for row in table if float(row[truth_col]) > 0]
    return 100 * sum(errors) / len(errors)


def collect():
    """(level, sample, error, method, share) -> MAPE of each seed."""
    values = defaultdict(list)
    for run in sorted(glob.glob(f"{OUT}/runs/*/done")):
        d = os.path.dirname(run)
        meta = dict(line.strip().split("=", 1) for line in open(run, encoding="utf-8") if "=" in line)
        for level, share, _, methods in ROWS:
            path = f"{d}/{level}_comparison.csv"
            if not os.path.exists(path):
                continue
            table = read_table(path)
            for m in methods:
                est_col = f"{COLUMN[m]} {share}"
                if table and est_col in table[0]:
                    values[(level, meta["sample"], meta["error"], m, share)].append(
                        mape(table, f"truth {share}", est_col))
    return values


values = collect()
# 0-100 %, more only if a whisker reaches above 100 % (an overestimate), so that no point is cut off.
TOP = max([100.0] + [statistics.mean(s) + (statistics.stdev(s) if len(s) > 1 else 0) for s in values.values()])
plt = plot_style.setup()
os.makedirs(f"{OUT}/plots", exist_ok=True)

for group, (title, samples) in GROUPS.items():
    if samples is None:
        samples = sorted({k[1] for k in values if k[1].startswith(group + "_")},
                         key=lambda s: p4_label(SAMPLES, s))
        labels = [p4_label(SAMPLES, s) for s in samples]
    else:
        labels = [(s.split("_", 1)[0][1:] + " " if s.split("_", 1)[0] != group else "")
                  + s.split("_", 1)[1].replace("_", " ") for s in samples]
    wide = len(samples) > 5
    fig, axes = plt.subplots(len(ROWS), len(ERRORS), figsize=(13 if wide else 9, 9.5), sharey=True, squeeze=False)
    for i, (level, share, row_title, methods) in enumerate(ROWS):
        for j, (error, error_title) in enumerate(ERRORS):
            ax = axes[i][j]
            width = 0.8 / len(methods)
            for k, m in enumerate(methods):
                name, color, marker = METHODS[m]
                xs, ys, lo, hi = [], [], [], []
                for x, s in enumerate(samples):
                    seeds = values.get((level, s, error, m, share))
                    if not seeds:
                        continue
                    mean = statistics.mean(seeds)
                    sd = statistics.stdev(seeds) if len(seeds) > 1 else 0.0
                    xs.append(x - 0.4 + width * (k + 0.5))
                    ys.append(mean)
                    lo.append(min(sd, mean))  # a MAPE is never below 0
                    hi.append(sd)
                ax.errorbar(xs, ys, yerr=[lo, hi], fmt=marker, color=color, ms=6, mec="white", mew=0.8,
                            elinewidth=1.2, capsize=0, label=name, zorder=3)
            ax.set_ylim(-2, TOP + 2)
            ax.set_yticks(range(0, int(TOP) + 1, 20))
            ax.yaxis.set_major_formatter(PercentFormatter(decimals=0))
            ax.set_xticks(range(len(samples)))
            ax.set_xticklabels(labels, rotation=40 if wide else 0, ha="right" if wide else "center",
                               fontsize=8 if wide else 9)
            ax.set_xlim(-0.6, len(samples) - 0.4)
            ax.grid(axis="x", visible=False)
            if i == 0:
                ax.set_title(error_title)
            if j == 0:
                ax.set_ylabel(f"{row_title}\nMAPE")
            if i < len(ROWS) - 1:
                ax.tick_params(labelbottom=False)
    # Plain marker handles: errorbar handles would draw a stray whisker in the legend.
    handles = [Line2D([], [], ls="", marker=mk, color=c, ms=6, mec="white", mew=0.8) for _, c, mk in METHODS.values()]
    order = [name for name, _, _ in METHODS.values()]
    fig.legend(handles, order, loc="upper center", ncol=len(order),
               bbox_to_anchor=(0.5, 0.955), handletextpad=0.3, columnspacing=1.6)
    fig.suptitle(f"{title}: MAPE der wahren Genome (0 % = perfekt)", y=0.99, fontsize=11)
    weight = "mit" if VARIANT == "weighted" else "ohne"
    fig.text(0.5, 0.005, f"Topic Models {weight} Konsistenzgewicht. Punkt = Mittelwert über die Seeds, "
             "Strich = ± eine Standardabweichung. 100 % = jedes wahre Genom verfehlt.",
             ha="center", fontsize=8, color=plot_style.MUTED)
    fig.tight_layout(rect=(0, 0.02, 1, 0.93))
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}/plots/{PREFIX}_{group}.{ext}", dpi=150)
    plt.close(fig)
    print(f"written {OUT}/plots/{PREFIX}_{group}.png/.pdf")
