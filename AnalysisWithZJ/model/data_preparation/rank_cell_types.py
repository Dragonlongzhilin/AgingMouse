"""Rebuild the frozen six-mark Top50 cell-type selection from the depth workbook.

Dependencies: pandas and its openpyxl Excel reader.
Inputs: the V3 input manifest, source depth workbook, and three frozen ranking tables.
Outputs: celltype_depth.tsv, celltype_depth_rank.tsv, and selected_celltypes_top50.tsv
under results/validation/model_inputs.
"""

import re
from pathlib import Path

import pandas as pd

# ---- Inputs, settings, and outputs ----

PROJECT = Path(__file__).resolve().parents[3]
COMMON = PROJECT.parent / "pairtag_model/output/EpiAging_AT_v3_dual5fold/00_common"
OUTPUT = PROJECT / "results/validation/model_inputs"
MARKS = ["H3K27ac", "H3K4me3", "H3K4me1", "H3K36me3", "H3K27me3", "H3K9me3"]
TISSUES = {
    "Cerebellum": "braincb",
    "Frontal cortex": "brainfc",
    "Hippocampus": "brainhip",
    **{name: name.lower() for name in (
        "Heart", "Liver", "Lung", "Kidney", "BAT",
        "Muscle", "Spleen", "Colon", "Skin", "Testis",
    )},
}
N_SELECTED = 50


# ---- Read and validate the depth workbook ----

def normalize_cell_name(name):
    # The frozen IDs drop slashes and replace spaces or hyphens with underscores.
    return re.sub(r"[\s-]+", "_", str(name).strip().replace("/", ""))


def read_depth_workbook():
    manifest = pd.read_csv(COMMON / "input_manifest.tsv", sep="\t")
    candidates = manifest.loc[manifest.path.str.endswith("/PT.info.cellType.xlsx"), "path"].tolist()
    if len(candidates) != 1:
        raise ValueError("Expected one frozen depth workbook")
    depth = pd.read_excel(candidates[0])
    assert depth.shape == (195, 20)
    depth.insert(0, "source_row", range(2, len(depth) + 2))
    depth["tissue_original"] = depth.tissue
    depth["celltype_original"] = depth.cellType
    depth["tissue_key"] = depth.tissue.map(TISSUES)
    depth["celltype"] = depth.cellType.map(normalize_cell_name)
    depth["celltype_id"] = depth.tissue_key + "_" + depth.celltype
    assert depth.tissue_key.notna().all() and depth.celltype_id.is_unique
    for mark in MARKS:
        column = f"{mark}.depth"
        depth[column] = pd.to_numeric(depth[column], errors="raise")
        assert depth[column].notna().all() and (depth[column] >= 0).all()
    return depth


# ---- Calculate and aggregate the six mark-specific ranks ----

def rank_by_six_marks(depth):
    ranked = depth.copy()
    rank_columns = []
    for mark in MARKS:
        rank_column = f"{mark}.depth_rank"
        ranked[rank_column] = ranked[f"{mark}.depth"].rank(method="dense", ascending=False).astype(int)
        rank_columns.append(rank_column)
    ranked["mean_depth_rank"] = ranked[rank_columns].mean(axis=1)
    ranked["worst_depth_rank"] = ranked[rank_columns].max(axis=1)
    ranked = ranked.sort_values(
        ["mean_depth_rank", "worst_depth_rank", "celltype_id"], kind="stable"
    ).reset_index(drop=True)
    ranked["overall_rank"] = range(1, len(ranked) + 1)
    ranked["selected_top50"] = ranked.overall_rank <= N_SELECTED
    return ranked


# ---- Check and save the three ranking tables ----

def compare_and_save(observed, name):
    reference = pd.read_csv(COMMON / name, sep="\t")
    # Excel and delimited exports may infer different integer/float column types.
    pd.testing.assert_frame_equal(observed, reference, check_dtype=False, rtol=1e-14, atol=0)
    observed.to_csv(OUTPUT / name, sep="\t", index=False)


def main():
    # Read depths, rank all cells, and retain the Top50.
    depth = read_depth_workbook()
    ranked = rank_by_six_marks(depth)
    selected = ranked.loc[ranked.selected_top50].reset_index(drop=True)
    # Compare each table with the frozen V3 selection before saving.
    OUTPUT.mkdir(parents=True, exist_ok=True)
    compare_and_save(depth, "celltype_depth.tsv")
    compare_and_save(ranked, "celltype_depth_rank.tsv")
    compare_and_save(selected, "selected_celltypes_top50.tsv")
    print(f"Ranks for {len(ranked)} cell types and all {len(selected)} selected IDs match the frozen tables.")


if __name__ == "__main__":
    main()
