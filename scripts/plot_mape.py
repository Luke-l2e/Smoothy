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

The topic models are the ones without consistency weight (smoothy.consistencySeverity=0), the only ones the
tests compute; naive and Bracken are the strict variants, as in the L1 figures. Point = mean over the seeds,
whiskers = +- one standard deviation (p4 has one seed, so none). The axis is logarithmic, since the values span
from hundredths of a percent to 100 %; values below FLOOR are drawn on the floor line, as in the L1 figures.

The same values go to <OUT>/plots/mape_<group>.md (one table per row of the figure: samples x error level and
method, mean +- standard deviation in percent) and, one line per value, to mape_<group>.csv.

usage: python3 plot_mape.py OUT_DIR SAMPLES_DIR    (e.g. data/projects/protozoa/tests
                                                    data/projects/protozoa/insilicoseq/samples)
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
from plot_tests_layout import ERRORS, GROUPS, METHODS, p4_label  # noqa: E402

OUT, SAMPLES = sys.argv[1], sys.argv[2]
PREFIX = "mape"
FLOOR = 0.01  # percent; smaller values sit on the floor line
ROWS = [("genome", "read", "Genomebene, Read-Anteil", ["naive", "unweighted", "FT unweighted"]),
        ("genome", "org", "Genomebene, Organismen-Anteil", ["naive", "unweighted", "FT unweighted"]),
        ("species", "read", "Artebene, Read-Anteil", ["unweighted", "FT unweighted", "Bracken"])]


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
                est_col = f"{m} {share}"
                if table and est_col in table[0]:
                    values[(level, meta["sample"], meta["error"], m, share)].append(
                        mape(table, f"truth {share}", est_col))
    return values


def percent(v):
    """A percentage with three significant digits and a decimal comma, e.g. 0,0123 or 26,5."""
    return f"{v:.3g}".replace(".", ",") if v >= 1e-3 or v == 0 else f"{v:.1e}".replace(".", ",")


def write_tables(group, samples, labels):
    """mape_<group>.md: per row of the figure a table, samples x (error, method), mean +- sd in percent;
    mape_<group>.csv: the same values one per line."""
    md = [f"# MAPE {group}: Mittelwert ± Standardabweichung über die Seeds, in %", "",
          "Topic Models ohne Konsistenzgewicht; naive und Bracken streng. Ohne ± bei nur einem Seed.", ""]
    rows = []
    for level, share, row_title, methods in ROWS:
        cols = [(e, et, m) for e, et in ERRORS for m in methods]
        md += [f"## {row_title}", "",
               "| Probe | " + " | ".join(f"{METHODS[m][0]}, {e}" for e, _, m in cols) + " |",
               "|---|" + "---:|" * len(cols)]
        for s, label in zip(samples, labels):
            cells = []
            for e, _, m in cols:
                seeds = values.get((level, s, e, m, share))
                if not seeds:
                    cells.append("–")
                    continue
                mean = statistics.mean(seeds)
                sd = statistics.stdev(seeds) if len(seeds) > 1 else None
                cells.append(percent(mean) + ("" if sd is None else " ± " + percent(sd)))
                rows.append([level, share, s, e, m, len(seeds), f"{mean:.6g}", "" if sd is None else f"{sd:.3g}"])
            md.append(f"| {label} | " + " | ".join(cells) + " |")
        md.append("")
    with open(f"{OUT}/plots/{PREFIX}_{group}.md", "w", encoding="utf-8") as f:
        f.write("\n".join(md))
    with open(f"{OUT}/plots/{PREFIX}_{group}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(["level", "share", "sample", "error", "method", "seeds", "mape mean", "mape sd"])
        w.writerows(rows)


values = collect()
# Up to 100 %, more only if a whisker reaches above it (an overestimate), so that no point is cut off.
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
                    y = max(mean, FLOOR)
                    xs.append(x - 0.4 + width * (k + 0.5))
                    ys.append(y)
                    lo.append(y - max(mean - sd, FLOOR) if sd else 0)
                    hi.append(sd)
                ax.errorbar(xs, ys, yerr=[lo, hi], fmt=marker, color=color, ms=6, mec="white", mew=0.8,
                            elinewidth=1.2, capsize=0, label=name, zorder=3)
            ax.set_yscale("log")
            ax.set_ylim(FLOOR / 1.6, TOP * 1.6)
            ax.axhline(FLOOR, color=plot_style.MUTED, lw=0.6, ls=":", zorder=1)
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g} %".replace(".", ",")))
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
    fig.text(0.5, 0.005, f"Topic Models ohne Konsistenzgewicht. Punkt = Mittelwert über die Seeds, "
             "Strich = ± eine Standardabweichung. 100 % = jedes wahre Genom verfehlt.\n"
             f"Logarithmische Achse; Werte unter {percent(FLOOR)} % liegen auf der gepunkteten Linie. "
             f"Werte als Tabelle: {PREFIX}_{group}.md",
             ha="center", fontsize=8, color=plot_style.MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 0.93))
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}/plots/{PREFIX}_{group}.{ext}", dpi=150)
    plt.close(fig)
    write_tables(group, samples, labels)
    print(f"written {OUT}/plots/{PREFIX}_{group}.png/.pdf/.md/.csv")
