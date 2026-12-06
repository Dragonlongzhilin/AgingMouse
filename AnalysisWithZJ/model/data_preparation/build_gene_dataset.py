"""Pack and verify one cell type from the frozen RNA and histone exports.

Dependencies: NumPy, pandas, and PyTorch.
Input argument: CELLTYPE from the frozen V3 registry.
Inputs: V3 RNA labels, histone signal, genomic geometry, and reference dataset.
Output: results/validation/model_inputs/CELLTYPE/gene_dataset_comparison.tsv.
Pass --save-dataset to write the verified dataset.pt to the same directory.
"""

import argparse
import hashlib
import pickle
from pathlib import Path

import numpy as np
import pandas as pd
import torch

# ---- Inputs, settings, and outputs ----

PROJECT = Path(__file__).resolve().parents[3]
V3_OUTPUT = Path(
    "/storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model"
    "/output/EpiAging_AT_v3_dual5fold"
)
COMMON = V3_OUTPUT / "00_common"
OUTPUT = PROJECT / "results/validation/model_inputs"
MARK_RESOLUTION = {
    "H3K27ac": 1_000,
    "H3K4me3": 1_000,
    "H3K4me1": 1_000,
    "H3K36me3": 10_000,
    "H3K27me3": 10_000,
    "H3K9me3": 10_000,
}
FEATURES = ["m3", "m27", "dist_to_tss_kb", "rel_gene_start", "overlap_gene"]
ANNOTATION_COLUMNS = ["gtf_gene_id", "chrom", "start", "end", "strand", "tss"]
MAX_TOKENS = 256


# ---- Read and validate frozen labels and histone signal ----

def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load_gene_labels(celltype, registry, geometry, path):
    labels = pd.read_csv(path, sep="\t")
    labels = labels.sort_values("gene_id", kind="stable").reset_index(drop=True)
    if not labels.gene_id.is_unique:
        raise ValueError(f"{celltype} has duplicate RNA gene labels")

    annotated = labels[labels.gene_id.isin(geometry["genes"])]
    has_signal = annotated.gene_id.map(
        lambda gene: any(
            registry[f"{mark}_present"]
            and len(geometry["resolutions"][resolution]["mapping"][gene][0]) > 0
            for mark, resolution in MARK_RESOLUTION.items()
        )
    )
    return annotated[has_signal].reset_index(drop=True)


def load_histone_signal(celltype, mark, coordinates):
    path = COMMON / "export/histone_raw" / f"{mark}__{celltype}.tsv.gz"
    table = pd.read_csv(path, sep="\t", dtype={"m3": np.float32, "m27": np.float32})
    np.testing.assert_array_equal(table.feature_id.to_numpy(), coordinates)
    signal = table[["m3", "m27"]].to_numpy()
    if not np.isfinite(signal).all() or (signal < 0).any():
        raise ValueError(f"Invalid signal values for {celltype} and {mark}")
    return signal, dict(role=mark, path=str(path), sha256=sha256(path))


# ---- Pack gene tokens and assemble the dataset ----

def pack_mark(gene_ids, geometry, signal, resolution):
    chunks = []
    masks = []
    before_truncation = []
    valid_counts = []
    for gene in gene_ids:
        indices, positions, n_before = geometry["mapping"][gene]
        before_truncation.append(n_before)
        if signal is None or len(indices) == 0:
            values = np.zeros((1, len(FEATURES)), dtype=np.float32)
            valid = np.zeros(1, dtype=bool)
        else:
            values = np.column_stack((signal[indices], positions)).astype(np.float32)
            valid = np.ones(len(values), dtype=bool)
            if len(values) > MAX_TOKENS or not np.isfinite(values).all():
                raise ValueError(f"Invalid token values for {gene}")
            if resolution == 10_000 and not (values[:, 4] > 0).all():
                raise ValueError(f"10 kb tokens up to the gene boundary must overlap {gene}")
        chunks.append(values)
        masks.append(valid)
        valid_counts.append(int(valid.sum()))

    present = np.asarray(valid_counts) > 0
    return {
        "tokens": torch.from_numpy(np.concatenate(chunks)),
        "valid_mask": torch.from_numpy(np.concatenate(masks)),
        "offsets": torch.tensor([0, *np.cumsum([len(chunk) for chunk in chunks])], dtype=torch.int64),
        "modality_present": torch.from_numpy(present),
    }, before_truncation, valid_counts


def make_dataset(celltype):
    registry = pd.read_csv(COMMON / "celltype_registry.tsv", sep="\t").set_index("celltype_id")
    row = registry.loc[celltype]
    if not row["include"]:
        raise ValueError(f"{celltype} is outside the frozen cohort")
    with (COMMON / "geometry/geometry.pkl").open("rb") as stream:
        geometry = pickle.load(stream)

    rna_path = COMMON / "export/rna_raw" / f"RNA_LABEL__{celltype}.tsv.gz"
    labels = load_gene_labels(celltype, row, geometry, rna_path)
    gene_ids = labels.gene_id.tolist()
    if not gene_ids:
        raise ValueError(f"{celltype} has no usable genes")

    metadata = labels.copy()
    metadata["tissue"] = row["tissue_key"]
    metadata["celltype"] = row["celltype"]
    metadata["celltype_id"] = celltype
    for column in ANNOTATION_COLUMNS:
        metadata[column] = [geometry["genes"][gene][column] for gene in gene_ids]

    sources = [dict(role="RNA_labels", path=str(rna_path), sha256=sha256(rna_path))]
    modalities = {}
    for mark, resolution in MARK_RESOLUTION.items():
        mark_geometry = geometry["resolutions"][resolution]
        signal = None
        if row[f"{mark}_present"]:
            signal, source = load_histone_signal(celltype, mark, mark_geometry["feature_ids"])
            sources.append(source)
        modality, before, counts = pack_mark(gene_ids, mark_geometry, signal, resolution)
        modalities[mark] = modality
        metadata[f"{mark}_n_before_truncation"] = before
        metadata[f"{mark}_n_valid_bins"] = counts
        metadata[f"{mark}_missing"] = ~modality["modality_present"].numpy()

    dataset = {
        "format_version": 3,
        "storage_layout": "packed_ragged",
        "celltype_id": celltype,
        "tissue": row["tissue_key"],
        "celltype": row["celltype"],
        "gene_ids": gene_ids,
        "labels": torch.tensor(labels.label.to_numpy(), dtype=torch.int64),
        "label_names": labels.type.tolist(),
        "marks": list(MARK_RESOLUTION),
        "feature_names": FEATURES,
        "modalities": modalities,
        "feature_schema_sha256": sha256(COMMON / "feature_schema.json"),
        "input_manifest_sha256": sha256(COMMON / "input_manifest.tsv"),
        "source_exports": sources,
    }
    return dataset, metadata


# ---- Compare metadata and tensor values with the frozen dataset ----

def compare_frozen(dataset, metadata, celltype):
    source = V3_OUTPUT / "01_processed" / celltype
    reference = torch.load(source / "dataset.pt", map_location="cpu", weights_only=True)
    if set(dataset) != set(reference):
        raise ValueError("The dataset fields differ from the frozen dataset")
    for field in dataset.keys() - {"modalities", "labels"}:
        if dataset[field] != reference[field]:
            raise ValueError(f"Frozen dataset field differs: {field}")
    torch.testing.assert_close(dataset["labels"], reference["labels"], rtol=0, atol=0)
    for mark in MARK_RESOLUTION:
        torch.testing.assert_close(
            dataset["modalities"][mark], reference["modalities"][mark], rtol=0, atol=0
        )
    expected = pd.read_csv(source / "gene_metadata.tsv", sep="\t")
    restored = metadata.copy()
    for column in ["logFC", "fdr"]:
        np.testing.assert_allclose(restored[column], expected[column], rtol=1e-14, atol=0)
        restored[column] = expected[column]
    pd.testing.assert_frame_equal(restored, expected, check_exact=True)


# ---- Run the input check and save the comparison ----

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("celltype", help="Cell type ID from the frozen V3 registry")
    parser.add_argument("--save-dataset", action="store_true", help="also write the verified tensor file")
    args = parser.parse_args()
    torch.set_num_threads(1)

    # Rebuild from frozen inputs and verify against the original dataset.
    dataset, metadata = make_dataset(args.celltype)
    compare_frozen(dataset, metadata, args.celltype)

    # Write the comparison and optionally the checked tensor file.
    output = OUTPUT / args.celltype
    output.mkdir(parents=True, exist_ok=True)
    summary = pd.DataFrame([
        {
            "celltype": args.celltype,
            "mark": mark,
            "n_genes": len(dataset["gene_ids"]),
            "valid_tokens": int(modality["valid_mask"].sum()),
            "missing_genes": int((~modality["modality_present"]).sum()),
            "matches_frozen": True,
        }
        for mark, modality in dataset["modalities"].items()
    ])
    summary.to_csv(output / "gene_dataset_comparison.tsv", sep="\t", index=False)
    if args.save_dataset:
        temporary = output / "dataset.pt.tmp"
        torch.save(dataset, temporary)
        temporary.replace(output / "dataset.pt")
    print(f"{args.celltype}: all labels and six modalities match the frozen gene dataset exactly")


if __name__ == "__main__":
    main()
