#!/usr/bin/env python3
"""Draws estimate against truth for the test samples p1-p4, one figure per sample group, both axes
logarithmic, laid out like the MAPE figures of plot_mape.py.

Each point is one truth genome (species) of one sample of the group and one method: the truth and the estimate
averaged over the seeds, the vertical whisker +- one standard deviation of the estimate (p4 has one seed, so
none). The dashed diagonal is estimate = truth; above it the method overestimates, below it underestimates, and
on a log axis the same vertical distance is the same factor. An estimate of 0 (genome missed) cannot be drawn on
a log axis and sits on the bottom line, a decade below the rarest truth. False positives (truth 0) are left out
for the same reason; they are in the FP mass of the summaries. Every point sits at its true x, so its distance
to the diagonal is exact; the markers are hollow and of decreasing size per method (first method largest), so
that points on top of each other stay visible. (Shifting the methods sideways instead would distort that
distance, since the diagonal rises with x.)

Writes <OUT>/plots/scatter_<group>.png and .pdf. Each figure has three rows and two columns:

    rows    genome level, read share     naive / core topic model / FT topic model
            genome level, organism share naive / core topic model / FT topic model
            species level, read share    core topic model / FT topic model / Bracken
    columns perfect reads, err10 reads

The values come from the per-run tables genome_comparison.csv and species_comparison.csv. The topic models are
the weighted ones or, with VARIANT `unweighted`, the ones without consistency weight (scatter_unweighted_<group>);
naive and Bracken are the strict variants, as in the other figures.

usage: python3 plot_scatter.py OUT_DIR SAMPLES_DIR [VARIANT]  (e.g. data/projects/protozoa/tests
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
from matplotlib.ticker import FuncFormatter  # noqa: E402
from plot_tests_layout import ERRORS, GROUPS, METHODS  # noqa: E402

OUT, SAMPLES = sys.argv[1], sys.argv[2]
VARIANT = sys.argv[3] if len(sys.argv) > 3 else "weighted"
if VARIANT not in ("weighted", "unweighted"):
    sys.exit("VARIANT must be weighted or unweighted, got " + VARIANT)
# Method of the figure (key of METHODS) -> its column prefix in the comparison tables.
COLUMN = {"naive": "naive", "weighted": VARIANT, "FT weighted": "FT " + VARIANT, "Bracken": "Bracken"}
PREFIX = "scatter" if VARIANT == "weighted" else "scatter_unweighted"
ROWS = [("genome", "read", "Genomebene, Read-Anteil", ["naive", "weighted", "FT weighted"]),
        ("genome", "org", "Genomebene, Organismen-Anteil", ["naive", "weighted", "FT weighted"]),
        ("species", "read", "Artebene, Read-Anteil", ["weighted", "FT weighted", "Bracken"])]
SIZES = [12, 8.5, 5]  # marker size of the 1st, 2nd, 3rd method of a panel: hollow and nested, so none hides another


def read_table(path):
    """The content of a CSV file: a list of its rows, each a dict from column name to value."""
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter=";"))


def collect():
    """(level, share, sample, error, method) -> {genome: [(truth, estimate) per seed]}, truth genomes only."""
    values = defaultdict(lambda: defaultdict(list))
    for run in sorted(glob.glob(f"{OUT}/runs/*/done")):
        d = os.path.dirname(run)
        meta = dict(line.strip().split("=", 1) for line in open(run, encoding="utf-8") if "=" in line)
        for level, share, _, methods in ROWS:
            path = f"{d}/{level}_comparison.csv"
            if not os.path.exists(path):
                continue
            table = read_table(path)
            key_col = "genome" if level == "genome" else "species"
            for m in methods:
                est_col = f"{COLUMN[m]} {share}"
                if not table or est_col not in table[0]:
                    continue
                for row in table:
                    truth = float(row[f"truth {share}"])
                    if truth > 0:
                        values[(level, share, meta["sample"], meta["error"], m)][row[key_col]].append(
                            (truth, float(row[est_col])))
    return values


values = collect()
plt = plot_style.setup()
os.makedirs(f"{OUT}/plots", exist_ok=True)

for group, (title, samples) in GROUPS.items():
    if samples is None:
        samples = sorted({k[2] for k in values if k[2].startswith(group + "_")})
    keys = [k for k in values if k[2] in samples]
    if not keys:
        continue
    truths = [t for k in keys for seeds in values[k].values() for t, _ in seeds]
    floor = min(truths) / 10  # estimates of 0 and below this are drawn here
    top = 1.5
    fig, axes = plt.subplots(len(ROWS), len(ERRORS), figsize=(9, 13), squeeze=False)
    for i, (level, share, row_title, methods) in enumerate(ROWS):
        for j, (error, error_title) in enumerate(ERRORS):
            ax = axes[i][j]
            ax.plot([floor, top], [floor, top], color=plot_style.MUTED, linewidth=1, linestyle="--", zorder=2)
            ax.axhline(floor, color=plot_style.GRID, linewidth=2, zorder=1)
            for k, m in enumerate(methods):
                name, color, marker = METHODS[m]
                xs, ys, lo, hi = [], [], [], []
                for s in samples:
                    for seeds in values.get((level, share, s, error, m), {}).values():
                        truth = statistics.mean(t for t, _ in seeds)
                        estimates = [e for _, e in seeds]
                        mean = max(statistics.mean(estimates), floor)
                        sd = statistics.stdev(estimates) if len(estimates) > 1 else 0.0
                        xs.append(truth)
                        ys.append(mean)
                        lo.append(min(sd, mean - floor))  # the whisker ends at the floor line
                        hi.append(sd)
                if xs:
                    ax.errorbar(xs, ys, yerr=[lo, hi], fmt=marker, color=color, ms=SIZES[k], mfc="none", mec=color,
                                mew=1.4, elinewidth=1.2, capsize=0, zorder=3 + k)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(floor / 1.6, top)
            ax.set_ylim(floor / 1.6, top)
            ax.set_aspect("equal")
            for axis in (ax.xaxis, ax.yaxis):
                axis.set_major_formatter(FuncFormatter(lambda v, _: f"{100 * v:g} %".replace(".", ",")))
            if i == 0:
                ax.set_title(error_title)
            if j == 0:
                ax.set_ylabel(f"{row_title}\ngeschätzt")
            if i == len(ROWS) - 1:
                ax.set_xlabel("wahr")
    handles = [Line2D([], [], ls="", marker=mk, color=c, ms=8, mfc="none", mec=c, mew=1.4)
               for _, c, mk in METHODS.values()]
    order = [name for name, _, _ in METHODS.values()]
    fig.legend(handles, order, loc="upper center", ncol=len(order),
               bbox_to_anchor=(0.5, 0.965), handletextpad=0.3, columnspacing=1.6)
    fig.suptitle(f"{title}: Schätzung gegen Wahrheit", y=0.99, fontsize=11)
    weight = "mit" if VARIANT == "weighted" else "ohne"
    fig.text(0.5, 0.005, f"Topic Models {weight} Konsistenzgewicht. Ein Punkt je wahrem Genom (Art) und Probe: "
             "Mittelwert über die Seeds, Strich = ± eine Standardabweichung.\nDiagonale = exakt. "
             "Punkte auf der unteren Linie: Schätzung 0 (verfehlt). Falsch-Positive (wahr 0) sind nicht gezeigt.",
             ha="center", fontsize=8, color=plot_style.MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}/plots/{PREFIX}_{group}.{ext}", dpi=150)
    plt.close(fig)
    print(f"written {OUT}/plots/{PREFIX}_{group}.png/.pdf")
