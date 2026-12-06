"""Figure S8c: mean RPKM profiles over age-up H3K4me3 peaks in hepatocytes.

Run from the project root with NumPy, Matplotlib, and pyBigWig after
prepare_liver_regions.R. Compare the signal matrices against bigWigs and
write a PDF, a PNG, and a table of the plotted mean profiles.
"""

import csv
import gzip
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
import pyBigWig

# ---- Inputs, outputs, and plot settings ----
PROJECT = Path("/storage/zhangyanxiaoLab/suzhuojie/projects/pairedtag_27ac_4me1")
TASK = "cryptic_transcription/liver_hep_up_pvalue_lt_0p01_log2fc_gt_1_four_signals"
SOURCE = PROJECT / "result" / TASK
REFERENCE = PROJECT / "logs" / TASK / "validation.log"
PREPARED_REGIONS = Path("results/validation")
OUTPUT = Path("results/figures/figureS8/figs8c")
PROFILE_TABLE = Path("results/validation/figs8c_profile_values.tsv")
FIGURE_SIZE = (8.8, 3.65)
FIGURE_DPI = 300
REGION_GROUPS = {"genebody": 742, "intergenic": 388}
SIGNALS = ("H3K4me3", "H3K4me1", "H3K27ac", "ATAC_male")
AGE_LABELS = {"Young": "Young", "Adult": "Adult", "Old": "Aged", "Aged": "Aged"}
COLORS = {"Young": "#2166AC", "Adult": "#FDAE61", "Aged": "#B2182B"}
WINDOW_BP = 1000
BIN_BP = 10
N_BINS = 2 * WINDOW_BP // BIN_BP


# ---- Read and validate matrix rows by chromosome, coordinates, and peak ID ----
def bed_keys(path):
    with path.open() as handle:
        return [tuple(row[:4]) for row in csv.reader(handle, delimiter="\t")
                if row and not row[0].startswith("#")]


def read_signal_matrix(signal):
    path = SOURCE / "03_matrix" / f"{signal}.center1kb.mat.gz"
    is_atac = signal == "ATAC_male"
    source_ages = ["Young_Male", "Adult_Male", "Aged_Male"] if is_atac else ["Young", "Old"]

    with gzip.open(path, "rt") as handle:
        header = json.loads(handle.readline()[1:])
        rows = list(csv.reader(handle, delimiter="\t"))

    assert header["sample_labels"] == source_ages
    assert header["sample_boundaries"] == list(range(0, (len(source_ages) + 1) * N_BINS, N_BINS))
    for field, value in {"upstream": WINDOW_BP, "downstream": WINDOW_BP,
                         "bin size": BIN_BP, "ref point": "center", "body": 0}.items():
        assert header[field] == [value] * len(source_ages)
    assert header["bin avg type"] == "mean" and header["missing data as zero"]
    assert not header["skip zeros"]

    used_regions = SOURCE / "03_matrix" / f"{signal}.used_regions.bed"
    keys = [tuple(row[:4]) for row in rows]
    assert keys == bed_keys(used_regions) and len(set(keys)) == len(keys)
    matrix_rows = {key: row[6:] for key, row in zip(keys, rows)}
    return [age.removesuffix("_Male") for age in source_ages], matrix_rows


def bigwig_path(signal, age):
    if signal == "ATAC_male":
        return (PROJECT / "data/public_data/caojunyue_atac_bed/liver_hepatocyte" /
                f"{age.lower()}_male_hepatocyte.bs50.RPKM.bw")

    base = Path("/storage/zhangyanxiaoLab/longzhilin/public_html/AgingMouse/PairedTag_new/liver")
    return base / signal / "cellType_age/bw" / f"{signal}.Hepatocytes_{age}.bw"


def verify_against_bigwig(signal, ages, keys, values):
    max_error = 0.0
    indices = sorted(set(range(0, len(keys), 50)) | {len(keys) - 1})
    for age_index, age in enumerate(ages):
        with pyBigWig.open(str(bigwig_path(signal, age))) as track:
            for index in indices:
                chrom, start, end, _ = keys[index]
                center = (int(start) + int(end)) // 2
                raw = track.values(chrom, center - WINDOW_BP, center + WINDOW_BP, numpy=True)
                expected = np.nan_to_num(raw.astype(float)).reshape(N_BINS, BIN_BP).mean(axis=1)
                actual = values[index, age_index]
                np.testing.assert_allclose(actual, expected, atol=1e-6, rtol=2e-5)
                max_error = max(max_error, float(np.abs(actual - expected).max()))
    return max_error


# ---- Compute mean profiles for the two region groups ----

def prepare_curves():
    reference = json.loads(REFERENCE.read_text())
    assert reference["passed"] and reference["curve_artist_and_export_checks_passed"]
    for record in reference["inputs"]:
        if record["type"] != "matrix":
            continue
        digest = hashlib.sha256()
        with Path(record["path"]).open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
        assert digest.hexdigest() == record["sha256"]

    reference_statistics = {(record["group"], record["signal"]): record
                            for record in reference["statistics"]}
    selected_regions = {}
    for group, expected_n in REGION_GROUPS.items():
        file_name = f"liver_Hepatocytes.{group}_up.bed"
        path = PREPARED_REGIONS / file_name
        assert path.read_bytes() == (SOURCE / "01_regions" / file_name).read_bytes()
        keys = bed_keys(path)
        assert len(keys) == len(set(keys)) == expected_n
        selected_regions[group] = keys

    curves = {}
    for signal in SIGNALS:
        ages, matrix_rows = read_signal_matrix(signal)
        for group, keys in selected_regions.items():
            values = np.asarray([matrix_rows[key] for key in keys], dtype=float)
            values = values.reshape(len(keys), len(ages), N_BINS)
            assert np.isfinite(values).all() and values.min() >= 0
            max_error = verify_against_bigwig(signal, ages, keys, values)
            assert max_error <= reference["max_abs_error"] + 1e-12
            expected = reference_statistics[group, signal]
            central_mean = values[:, :, 75:125].mean(axis=(0, 2))
            np.testing.assert_allclose(
                central_mean,
                [expected["center_pm250bp_RPKM"][age] for age in ages],
                rtol=1e-12,
            )
            assert expected["n"] == len(keys)
            curves[group, signal] = ages, values.mean(axis=0)
    return curves


# ---- Draw the manuscript panels and collect plotted values ----

def draw_profiles(curves):
    positions = np.arange(-WINDOW_BP + BIN_BP / 2, WINDOW_BP, BIN_BP)
    figure, axes = plt.subplots(2, 4, figsize=FIGURE_SIZE)
    layout = (("H3K4me3", "H3K4me1"), ("H3K27ac", "ATAC_male"))
    rows = []
    for group_index, group in enumerate(REGION_GROUPS):
        for row_index, row_signals in enumerate(layout):
            for signal_index, signal in enumerate(row_signals):
                axis = axes[row_index, 2 * group_index + signal_index]
                ages, data = curves[group, signal]
                for age, values in zip(ages, data):
                    label = AGE_LABELS[age]
                    axis.plot(positions, values, color=COLORS[label], lw=1, label=label)
                    rows.extend((group, signal, age, x, y) for x, y in zip(positions, values))
                axis.set_title("ATAC" if signal == "ATAC_male" else signal, fontsize=10, pad=3)
                axis.set_xticks([-1000, 0, 1000], ["-1.0", "Center", "1.0"])
                axis.set_xlim(-1000, 1000)
                axis.tick_params(labelsize=8)
                if group_index == signal_index == 0:
                    axis.set_ylabel("RPKM", fontsize=9)

    figure.suptitle("Liver hepatocytes", y=0.99, fontsize=12)
    figure.text(0.27, 0.91, "Genebody", ha="center", fontsize=10)
    figure.text(0.75, 0.91, "Intergenic", ha="center", fontsize=10)
    handles, labels = axes[1, 3].get_legend_handles_labels()
    figure.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.01),
                  ncol=3, frameon=False, fontsize=8)
    figure.subplots_adjust(left=0.085, right=0.985, top=0.83, bottom=0.19,
                          wspace=0.31, hspace=0.61)

    return figure, rows


# ---- Save the plotted values and figures ----

def main():
    figure, rows = draw_profiles(prepare_curves())
    with PROFILE_TABLE.open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["context", "signal", "age", "peak_center_offset_bp", "mean_RPKM"])
        writer.writerows(rows)
    figure.savefig(OUTPUT.with_suffix(".pdf"), facecolor="white")
    figure.savefig(OUTPUT.with_suffix(".png"), facecolor="white", dpi=FIGURE_DPI)
    plt.close(figure)


if __name__ == "__main__":
    main()
