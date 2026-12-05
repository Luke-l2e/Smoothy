"""Methods, error levels and sample groups shared by the test figures (plot_tests.py, plot_mape.py)."""
import os

# One colour and marker per method in every figure. Two of the three colour slots per panel are the
# palette's first slots; the naive baseline is neutral grey. Validated all-pairs for colour-vision deficiency
# (blue, orange, aqua); every method also has its own marker and a legend.
METHODS = {
    "naive": ("naive", "#8a8984", "s"),
    "unweighted": ("Topic Model (core)", "#2a78d6", "o"),
    "FT unweighted": ("Topic Model (FT)", "#eb6834", "D"),
    "Bracken": ("Bracken", "#1baf7a", "^"),
}
ERRORS = [("perfect", "fehlerfreie Reads"), ("err10", "err10 (10 % Fehler pro Base)")]
GROUPS = {
    "p1": ("Probe 1: weit entfernte Gattungen (Kontrolle)", ["p1_equal", "p1_skew"]),
    "p2": ("Probe 2: eng verwandt, alle Verwandten in der Probe", ["p2_equal", "p2_skew_a", "p2_skew_b"]),
    "p3": ("Probe 3: nur ein Verwandter in der Probe", ["p3a_equal", "p3a_skew", "p3b_equal", "p3b_skew"]),
    "p4": ("Probe 4: je ein Genom allein (ein Seed)", None),
}


def p4_label(samples_dir, sample):
    """p4_5741 -> 'Giardia duodenalis' from the comment in the sample file, else the tax id."""
    path = f"{samples_dir}/{sample}.tsv"
    if os.path.exists(path):
        for line in open(path, encoding="utf-8"):
            if line.strip() and not line.startswith("#") and "#" in line:
                return line.split("#", 1)[1].strip()
    return sample.split("_", 1)[1]
