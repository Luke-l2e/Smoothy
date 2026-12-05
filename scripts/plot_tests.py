#!/usr/bin/env python3
"""Draws the L1 distance to the truth for the test samples p1-p4, one figure per sample group.

Reads summary_genome.csv and summary_species.csv written by summarize_tests.py (mean and standard deviation
over the seeds) and writes <OUT>/plots/l1_<group>.png and .pdf. Each figure has three rows and two columns:

    rows    genome level, read share     naive / core topic model / FT topic model
            genome level, organism share naive / core topic model / FT topic model
            species level, read share    core topic model / FT topic model / Bracken
    columns perfect reads, err10 reads

Kraken2 and Bracken stop at the species, so they only appear on species level. The topic models are the
ones without consistency weight (smoothy.consistencySeverity=0), the only ones the tests compute; naive
and Bracken the strict variants: mass a method cannot give to a genome (species) counts as error, as it does for the topic models. Whiskers are +- one
standard deviation over the seeds (p4 has one seed, so none). The axis is logarithmic, since the values span
four orders of magnitude; values below FLOOR are drawn on the floor line.

usage: python3 plot_tests.py OUT_DIR SAMPLES_DIR     (e.g. data/projects/protozoa/tests
                                                      data/projects/protozoa/insilicoseq/samples)
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_style  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from plot_tests_layout import ERRORS, GROUPS, METHODS, p4_label  # noqa: E402

OUT, SAMPLES = sys.argv[1], sys.argv[2]
FLOOR = 1e-4

ROWS = [("genome", "l1 read", "Genomebene, Read-Anteil", ["naive", "unweighted", "FT unweighted"]),
        ("genome", "l1 org", "Genomebene, Organismen-Anteil", ["naive", "unweighted", "FT unweighted"]),
        ("species", "l1 read", "Artebene, Read-Anteil", ["unweighted", "FT unweighted", "Bracken"])]


def read(level):
    with open(f"{OUT}/summary_{level}.csv", encoding="utf-8") as f:
        return {(row["sample"], row["error"], row["method"]): row for row in csv.DictReader(f, delimiter=";")}


data = {"genome": read("genome"), "species": read("species")}
plt = plot_style.setup()
os.makedirs(f"{OUT}/plots", exist_ok=True)

for group, (title, samples) in GROUPS.items():
    if samples is None:
        samples = sorted({s for s, _, _ in data["genome"] if s.startswith(group + "_")},
                         key=lambda s: p4_label(SAMPLES, s))
        labels = [p4_label(SAMPLES, s) for s in samples]
    else:
        # p2_skew_a -> "skew a", p3a_equal -> "3a equal" (keeps the sub-sample when the group has several)
        labels = [(s.split("_", 1)[0][1:] + " " if s.split("_", 1)[0] != group else "")
                  + s.split("_", 1)[1].replace("_", " ") for s in samples]
    wide = len(samples) > 5
    fig, axes = plt.subplots(len(ROWS), len(ERRORS), figsize=(13 if wide else 9, 9.5), sharey=True, squeeze=False)
    for i, (level, col, row_title, methods) in enumerate(ROWS):
        for j, (error, error_title) in enumerate(ERRORS):
            ax = axes[i][j]
            width = 0.8 / len(methods)
            for k, m in enumerate(methods):
                name, color, marker = METHODS[m]
                xs, ys, lo, hi = [], [], [], []
                for x, s in enumerate(samples):
                    row = data[level].get((s, error, m))
                    if row is None or row[f"{col} mean"] == "":
                        continue
                    mean = float(row[f"{col} mean"])
                    sd = float(row[f"{col} sd"]) if row[f"{col} sd"] else 0.0
                    y = max(mean, FLOOR)
                    xs.append(x - 0.4 + width * (k + 0.5))
                    ys.append(y)
                    lo.append(y - max(mean - sd, FLOOR) if sd else 0)
                    hi.append(sd)
                ax.errorbar(xs, ys, yerr=[lo, hi], fmt=marker, color=color, ms=6, mec="white", mew=0.8,
                            elinewidth=1.2, capsize=0, label=name, zorder=3)
            ax.set_yscale("log")
            ax.set_ylim(FLOOR / 1.6, 3)
            ax.axhline(FLOOR, color=plot_style.MUTED, lw=0.6, ls=":", zorder=1)
            ax.set_xticks(range(len(samples)))
            ax.set_xticklabels(labels, rotation=40 if wide else 0, ha="right" if wide else "center",
                               fontsize=8 if wide else 9)
            ax.set_xlim(-0.6, len(samples) - 0.4)
            ax.grid(axis="x", visible=False)
            if i == 0:
                ax.set_title(error_title)
            if j == 0:
                ax.set_ylabel(f"{row_title}\nL1 zur Wahrheit")
            if i < len(ROWS) - 1:
                ax.tick_params(labelbottom=False)
    # Plain marker handles: errorbar handles would draw a stray whisker in the legend.
    handles = [Line2D([], [], ls="", marker=mk, color=c, ms=6, mec="white", mew=0.8) for _, c, mk in METHODS.values()]
    order = [name for name, _, _ in METHODS.values()]
    fig.legend(handles, order, loc="upper center", ncol=len(order),
               bbox_to_anchor=(0.5, 0.955), handletextpad=0.3, columnspacing=1.6)
    fig.suptitle(f"{title}: L1-Abstand zur Wahrheit (0 = perfekt, 2 = völlig daneben)", y=0.99, fontsize=11)
    fig.text(0.5, 0.005, f"Topic Models ohne Konsistenzgewicht. Punkt = Mittelwert über die Seeds, "
             f"Strich = ± eine Standardabweichung.\n"
             f"Logarithmische Achse; Werte unter {FLOOR:g} liegen auf der gepunkteten Linie.",
             ha="center", fontsize=8, color=plot_style.MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 0.93))
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}/plots/l1_{group}.{ext}", dpi=150)
    plt.close(fig)
    print(f"written {OUT}/plots/l1_{group}.png/.pdf")
