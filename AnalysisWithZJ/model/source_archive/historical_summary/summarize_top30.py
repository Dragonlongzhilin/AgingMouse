"""Aggregate validated V5 Full cells without invoking any test model."""
import argparse
import json
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

PROJECT = Path("/storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model")
LAUNCHER = PROJECT / "code/models/v5_launchers/top30_full_20260923"
CONFIG = json.loads((LAUNCHER / "configs/top30_full.yaml").read_text())
CELLS = json.loads((PROJECT / "code/models/EpiAging_AT_v4/configs/top30.yaml").read_text())["celltypes"]
RESULT = Path(CONFIG["result_root"])
COLON = "colon_Colonic_epithelial_cells"
MIGRATION = (PROJECT / "output/EpiAging_AT_v5/operations/"
             "pilot_code_migration_20260923")


def source_root(cell):
    if cell == COLON and (RESULT / "manifest/reused_colon.json").exists():
        receipt = json.loads((RESULT / "manifest/reused_colon.json").read_text())
        assert receipt["status"] == "approved" and receipt["celltype"] == COLON
        assert (MIGRATION / "migration_status.txt").read_text().startswith("passed")
        root = Path(receipt["pilot_root"])
        assert root == (PROJECT / "output/EpiAging_AT_v5/pilots" / COLON /
                        "full_transformer_seed42_20260922")
        return root
    return RESULT / "run_records" / "top30" / cell


def collect():
    rows, gap_rows = [], []
    for cell in CELLS:
        root = source_root(cell)
        checked = json.loads((root / "summary/validation.json").read_text())
        assert checked["status"] == "passed" and checked["celltype"] == cell
        pooled = json.loads((root / "summary/pooled_metrics.json").read_text())
        gaps = pd.read_csv(root / "summary/validation_test_gap.tsv", sep="\t")
        assert len(gaps) == 5 and set(gaps.fold) == {1, 2, 3, 4, 5}
        oof = pd.read_csv(root / "summary/test_oof_predictions.tsv.gz", sep="\t")
        assert len(oof) == checked["genes"] and oof.gene_id.is_unique
        assert pooled["v5"]["n_samples"] == len(oof)
        for model in ("v4", "v5"):
            assert pooled[model]["n_samples"] == len(oof)
        rows.append(dict(celltype=cell, n_genes=len(oof),
                         v4_accuracy=pooled["v4"]["acc"],
                         v5_accuracy=pooled["v5"]["acc"],
                         delta_accuracy=pooled["v5"]["acc"]-pooled["v4"]["acc"],
                         v4_macro_f1=pooled["v4"]["macro_f1"],
                         v5_macro_f1=pooled["v5"]["macro_f1"],
                         delta_macro_f1=pooled["v5"]["macro_f1"]-pooled["v4"]["macro_f1"],
                         validation_minus_test_macro_f1_mean=
                         gaps.validation_minus_test_macro_f1.mean()))
        for record in gaps.to_dict("records"):
            gap_rows.append(dict(celltype=cell, **record))
    return pd.DataFrame(rows), pd.DataFrame(gap_rows)


def plot(summary, output):
    output.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d")
    ordered = summary.sort_values("validation_minus_test_macro_f1_mean")
    fig, ax = plt.subplots(figsize=(13, 10), constrained_layout=True)
    ax.barh(ordered.celltype, ordered.validation_minus_test_macro_f1_mean,
            color="#3e8c72")
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Mean validation minus test Macro-F1 across five folds")
    ax.set_title("V5 Top30 Full | independent validation–test gap")
    fig.savefig(output / f"v5_top30_full_validation_test_gap_{stamp}.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 8), constrained_layout=True)
    ax.scatter(summary.v4_macro_f1, summary.v5_macro_f1, color="#4477aa")
    for row in summary.itertuples():
        ax.annotate(row.celltype, (row.v4_macro_f1, row.v5_macro_f1),
                    fontsize=6, alpha=0.8)
    ax.plot([0, 1], [0, 1], color="gray", linestyle="--")
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="V4 reused held-out Macro-F1",
           ylabel="V5 independent test Macro-F1",
           title="V5 Top30 Full | paired V4–V5 cohorts")
    fig.savefig(output / f"v5_top30_full_v4_paired_macro_f1_{stamp}.png", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    assert len(CELLS) == len(set(CELLS)) == 30
    summary, gaps = collect()
    assert len(summary) == 30 and len(gaps) == 150
    if not args.check_only:
        folder = RESULT / "summary"
        folder.mkdir(parents=True, exist_ok=True)
        summary.to_csv(folder / "top30_full_metrics.tsv", sep="\t", index=False)
        gaps.to_csv(folder / "top30_validation_test_gap.tsv", sep="\t", index=False)
        plot(summary, RESULT / "plots")
    print(json.dumps(dict(status="passed", cells=len(summary), folds=len(gaps),
                          written=not args.check_only)))


if __name__ == "__main__":
    main()
