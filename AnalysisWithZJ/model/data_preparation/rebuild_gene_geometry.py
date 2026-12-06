"""Rebuild the V3 gene and bin geometry from mm10 GTF and frozen bin coordinates.

Dependencies: NumPy and pandas.
Inputs: the frozen V3 Top50 labels, mm10 GTF, bin coordinates, and geometry pickle.
Output: results/validation/model_inputs/gene_geometry_comparison.tsv.
"""

import hashlib
import pickle
import re
from pathlib import Path

import numpy as np
import pandas as pd

# ---- Inputs, settings, and outputs ----

PROJECT = Path(__file__).resolve().parents[3]
COMMON = PROJECT.parent / "pairtag_model/output/EpiAging_AT_v3_dual5fold/00_common"
OUTPUT = PROJECT / "results/validation/model_inputs"
BIN_SETTINGS = {
    1_000: (["H3K27ac", "H3K4me3", "H3K4me1"], 2_000),
    10_000: (["H3K36me3", "H3K27me3", "H3K9me3"], 0),
}
MAX_TOKENS = 256


# ---- Read the cell-type labels, gene annotation, and genomic bins ----

def wanted_symbols():
    celltypes = pd.read_csv(COMMON / "selected_celltypes_top50.tsv", sep="\t")
    wanted = set()
    for celltype in celltypes.celltype_id:
        path = COMMON / "export/rna_raw" / f"RNA_LABEL__{celltype}.tsv.gz"
        wanted.update(pd.read_csv(path, sep="\t", usecols=["gene_id"]).gene_id)
    return wanted


def read_gene_annotation(wanted):
    manifest = pd.read_csv(COMMON / "input_manifest.tsv", sep="\t").set_index("role")
    genes = {}
    for line in Path(manifest.loc["GTF", "path"]).open():
        if line.startswith("#"):
            continue
        columns = line.rstrip("\n").split("\t")
        if len(columns) != 9 or columns[2] != "gene":
            continue
        attributes = dict(re.findall(r'(\w+) "([^"]*)"', columns[8]))
        ensembl = attributes["gene_id"]
        symbol = attributes.get("gene_name", ensembl)
        if symbol not in wanted or symbol in genes:
            continue
        start, end = int(columns[3]) - 1, int(columns[4])
        strand = columns[6]
        assert end > start and strand in ("+", "-")
        genes[symbol] = {
            "gtf_gene_id": ensembl, "chrom": columns[0], "start": start, "end": end,
            "strand": strand, "tss": start if strand == "+" else end,
        }
    return genes


def read_bins(marks, resolution):
    reference = None
    digests = {}
    for mark in marks:
        path = COMMON / "bin_coordinates" / f"{mark}.tsv.gz"
        ids = pd.read_csv(path, sep="\t").feature_id
        digests[mark] = hashlib.sha256(("\n".join(ids) + "\n").encode()).hexdigest()
        if reference is None:
            reference = ids
        else:
            np.testing.assert_array_equal(reference.to_numpy(), ids.to_numpy())

    coordinates = reference.str.extract(r"^([^:]+):(\d+)-(\d+)$")
    assert not coordinates.isna().to_numpy().any()
    chromosome = coordinates[0].to_numpy()
    start = coordinates[1].to_numpy(dtype=np.int64) - 1
    end = coordinates[2].to_numpy(dtype=np.int64)
    assert np.all((start >= 0) & (end > start) & (end - start <= resolution))

    by_chromosome = {}
    for name in pd.unique(chromosome):
        indices = np.flatnonzero(chromosome == name)
        starts, ends = start[indices], end[indices]
        assert np.all(np.diff(starts) > 0) and np.all(ends[:-1] <= starts[1:])
        by_chromosome[name] = (indices, starts, ends)
    return reference.to_numpy(), by_chromosome, digests


# ---- Map candidate bins and calculate their positions ----

def gene_bin_positions(gene, bins, flank):
    if bins is None:
        return np.empty(0, dtype=np.int64), np.empty((0, 3), dtype=np.float32), 0
    indices, starts, ends = bins
    start, end, tss = (gene[column] for column in ("start", "end", "tss"))
    left = np.searchsorted(ends, max(0, start - flank), side="right")
    right = np.searchsorted(starts, end + flank, side="left")
    candidates = np.arange(left, right, dtype=np.int64)
    centers = (starts[candidates] + ends[candidates]) / 2
    order = np.lexsort((ends[candidates], starts[candidates], np.abs(centers - tss)))
    selected = candidates[order[:MAX_TOKENS]]
    bin_start, bin_end = starts[selected], ends[selected]
    centers = (bin_start + bin_end) / 2
    overlap = np.maximum(0, np.minimum(bin_end, end) - np.maximum(bin_start, start))
    positions = np.column_stack((
        (centers - tss) / 1_000, (centers - start) / (end - start),
        overlap / (bin_end - bin_start),
    )).astype(np.float32)
    return indices[selected], positions, len(candidates)


# ---- Compare the rebuilt geometry with the frozen geometry and save ----

def main():
    # Check the RNA-derived gene selection and annotations.
    with (COMMON / "geometry/geometry.pkl").open("rb") as stream:
        frozen = pickle.load(stream)
    wanted = wanted_symbols()
    genes = read_gene_annotation(wanted)
    assert len(wanted) == frozen["wanted_genes"]
    assert list(genes) == list(frozen["genes"]) and genes == frozen["genes"]

    # Compare bin identities, coordinate digests, and every gene-to-bin mapping.
    summaries = []
    for resolution, (marks, flank) in BIN_SETTINGS.items():
        feature_ids, chromosomes, digests = read_bins(marks, resolution)
        expected = frozen["resolutions"][resolution]
        np.testing.assert_array_equal(feature_ids, expected["feature_ids"])
        assert digests == expected["coordinate_hashes"]
        for symbol, gene in genes.items():
            indices, positions, count = gene_bin_positions(gene, chromosomes.get(gene["chrom"]), flank)
            expected_indices, expected_positions, expected_count = expected["mapping"][symbol]
            np.testing.assert_array_equal(indices, expected_indices)
            np.testing.assert_array_equal(positions, expected_positions)
            assert count == expected_count
        summaries.append({
            "bin_width": resolution, "flank": flank, "n_bins": len(feature_ids),
            "n_genes": len(genes), "matches_frozen": True,
        })

    # Save the verified summary for both bin resolutions.
    OUTPUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(summaries).to_csv(OUTPUT / "gene_geometry_comparison.tsv", sep="\t", index=False)
    print(f"Geometry matches at both resolutions for all {len(genes):,} gene symbols.")


if __name__ == "__main__":
    main()
