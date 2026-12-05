#!/usr/bin/env python3
"""Count raw cis contacts by biological pool or from whole-brain cell-type matrices."""

import argparse
import csv
import gzip
import re
import sys
import tarfile
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd


BIN_SIZE = 10_000
MIN_DISTANCE_BINS = 1_000
MAX_DISTANCE_BINS = 4_000
DISTANCE_COUNT = MAX_DISTANCE_BINS - MIN_DISTANCE_BINS + 1
MIN_CONTACTS_PER_POOL = 100
MIN_COMMON_DISTANCES = 2_401
CHROMOSOMES = tuple(f"chr{index}" for index in range(1, 20))
AGES = ("8wk", "18mo")
CATEGORIES = {"C1": 0, "C2": 1, "Other": 2, "Exclude": -1}
PAIR_NAMES = ("C1-C1", "C2-C2", "Other-Other", "C1-C2", "C1-Other", "C2-Other")
PAIR_CODES = np.array([[0, 3, 4], [3, 1, 5], [4, 5, 2]], dtype=np.int8)
COUNT_SIZE = DISTANCE_COUNT * len(PAIR_NAMES)
CONTACT_FIELDS = {
    0: np.int8,
    1: str,
    2: np.int64,
    3: np.int64,
    4: np.int8,
    5: str,
    6: np.int64,
    7: np.int64,
}
CHUNK_SIZE = 250_000
CELLS_PER_TASK = 8
POOL_COLUMNS = ["region", "cell_type", "age", "pool"]
COUNT_COLUMNS = [*POOL_COLUMNS, "n_cells", "distance_bp", "pair", "count"]
POOLED_REGION = "All_brain_regions"
POOLED_LABEL = "pooled"
ARCHIVE_NAME = re.compile(
    r"(?P<gsm>GSM[0-9]+)_(?P<source_type>[A-Za-z0-9_.-]+)\.(?P<age>8wk|18mo)"
    r"\.contact\.tsv\.gz\.tar\.gz"
)
CONTACT_SUFFIX = ".hisat3n_dna.all_reads.3C.contact.tsv.gz"


def read_manifest(path, rank):
    cells = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    fields = ["candidate_rank", "file", "cell", *POOL_COLUMNS]
    missing = set(fields) - set(cells.columns)
    if missing:
        raise ValueError(f"Cell manifest is missing columns: {', '.join(sorted(missing))}")
    if "source_type" in cells.columns:
        fields.append("source_type")
    if rank is not None:
        cells = cells.loc[cells["candidate_rank"].eq(str(rank))]
    cells = cells.loc[:, fields].copy()
    if cells.empty:
        selected = "any eligible group" if rank is None else f"candidate rank {rank}"
        raise ValueError(f"No cells assigned to {selected}")
    if cells.eq("").any().any():
        raise ValueError("Selected cells have empty required manifest fields")
    if not cells["candidate_rank"].str.fullmatch("[1-9][0-9]*").all():
        raise ValueError("Candidate ranks must be positive integers")
    cells["candidate_rank"] = cells["candidate_rank"].astype(int)
    candidates = cells[["candidate_rank", "region", "cell_type"]].drop_duplicates()
    if candidates["candidate_rank"].duplicated().any() or candidates.duplicated(["region", "cell_type"]).any():
        raise ValueError("Each candidate rank must identify exactly one region and cell type")
    if cells["cell"].duplicated().any() or cells["file"].duplicated().any():
        raise ValueError("Selected groups have duplicate cell IDs or file paths")
    if set(cells["age"]) != set(AGES):
        raise ValueError(f"Selected groups must contain ages {', '.join(AGES)}")
    replication = cells.groupby(["candidate_rank", "age"])["pool"].nunique().unstack().reindex(columns=AGES)
    if replication.isna().any().any() or (replication < 2).any().any():
        raise ValueError("Each candidate must have at least two pools at both ages")
    for filename in cells["file"]:
        contact = Path(filename)
        if not contact.is_absolute() or not contact.is_file():
            raise ValueError(f"Contact file is missing or path is not absolute: {contact}")
    return cells


def read_pooled_sources(path):
    sources = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    fields = ["source_type", "cell_type", "age", "n_cells"]
    missing = set(fields) - set(sources.columns)
    if missing:
        raise ValueError(f"Pooled source manifest is missing columns: {', '.join(sorted(missing))}")
    sources = sources.loc[:, fields]
    if sources.empty or sources.eq("").any().any():
        raise ValueError("Pooled source manifest has no rows or contains empty fields")
    if not sources["source_type"].str.fullmatch(r"[A-Za-z0-9_.-]+").all():
        raise ValueError("Invalid matrix source label in pooled manifest")
    if not sources["n_cells"].str.fullmatch(r"[1-9][0-9]*").all():
        raise ValueError("Pooled cell counts must be positive integers")
    sources["n_cells"] = sources["n_cells"].astype(np.int64)
    if sources.duplicated(["cell_type", "age"]).any() or set(sources["age"]) != set(AGES):
        raise ValueError("Pooled manifest must have exactly one source per cell type and age")
    age_counts = sources.groupby("cell_type")["age"].nunique()
    if (age_counts != len(AGES)).any():
        raise ValueError("Both ages must be present for every pooled cell type")
    labels = sources[["source_type", "cell_type"]].drop_duplicates()
    if labels["source_type"].duplicated().any() or labels["cell_type"].duplicated().any():
        raise ValueError("Source and metadata cell-type labels must map one-to-one")
    return sources


def read_annotation(path):
    bins = pd.read_csv(path, sep="\t", keep_default_na=False)
    required = {"chr", "start", "end", "category"}
    missing = required - set(bins.columns)
    if missing:
        raise ValueError(f"Bin annotation is missing columns: {', '.join(sorted(missing))}")
    if set(bins["chr"]) != set(CHROMOSOMES):
        raise ValueError("Bin annotation must cover exactly chr1 through chr19")
    if set(bins["category"]) - set(CATEGORIES):
        raise ValueError("Bin annotation contains an unknown category")
    if not all(pd.api.types.is_integer_dtype(bins[field]) for field in ("start", "end")):
        raise ValueError("Bin starts and ends must be integers")

    chromosome_lengths = np.empty(len(CHROMOSOMES), dtype=np.int64)
    labels = []
    for index, chromosome in enumerate(CHROMOSOMES):
        chromosome_bins = bins.loc[bins["chr"].eq(chromosome)].sort_values("start")
        starts = chromosome_bins["start"].to_numpy()
        ends = chromosome_bins["end"].to_numpy()
        if (
            not np.array_equal(starts, np.arange(len(starts)) * BIN_SIZE)
            or not np.array_equal(ends[:-1], starts[1:])
            or not 0 < ends[-1] - starts[-1] <= BIN_SIZE
        ):
            raise ValueError(f"{chromosome} does not have consecutive 10 kb bins from zero")
        chromosome_lengths[index] = ends[-1]
        labels.append(chromosome_bins["category"].map(CATEGORIES).to_numpy(dtype=np.int8))

    lookup = np.full((len(CHROMOSOMES), max(map(len, labels))), -1, dtype=np.int8)
    for index, chromosome_labels in enumerate(labels):
        lookup[index, : len(chromosome_labels)] = chromosome_labels
    return chromosome_lengths, lookup


def initialize_worker(chromosome_lengths, labels):
    global CHROMOSOME_LENGTHS, BIN_LABELS
    CHROMOSOME_LENGTHS = chromosome_lengths
    BIN_LABELS = labels


def count_cell(filename):
    return count_contact(filename, filename)


def count_contact(source, description):
    counts = np.zeros(COUNT_SIZE, dtype=np.int64)
    eligible_contacts = 0
    excluded_contacts = 0
    row_count = 0
    try:
        with pd.read_csv(
            source,
            sep="\t",
            header=None,
            dtype=CONTACT_FIELDS,
            keep_default_na=False,
            chunksize=CHUNK_SIZE,
            compression="gzip",
        ) as reader:
            for chunk in reader:
                if len(chunk.columns) != len(CONTACT_FIELDS):
                    raise ValueError(f"Expected 8 contact columns, found {len(chunk.columns)}")
                row_count += len(chunk)
                if chunk[1].eq("").any() or chunk[5].eq("").any():
                    raise ValueError("A contact has an empty chromosome field")
                chr1 = pd.Categorical(chunk[1], categories=CHROMOSOMES).codes
                chr2 = pd.Categorical(chunk[5], categories=CHROMOSOMES).codes
                pos1 = chunk[2].to_numpy()
                pos2 = chunk[6].to_numpy()
                if (
                    (pos1 < 0).any()
                    or (pos2 < 0).any()
                    or ((chr1 >= 0) & (pos1 >= CHROMOSOME_LENGTHS[chr1])).any()
                    or ((chr2 >= 0) & (pos2 >= CHROMOSOME_LENGTHS[chr2])).any()
                ):
                    raise ValueError("Contact anchor coordinate lies outside its chromosome")

                cis = (chr1 >= 0) & (chr1 == chr2)
                chrom = chr1[cis]
                bin1 = pos1[cis] // BIN_SIZE
                bin2 = pos2[cis] // BIN_SIZE
                distances = np.abs(bin2 - bin1)
                within_range = (distances >= MIN_DISTANCE_BINS) & (distances <= MAX_DISTANCE_BINS)
                chrom = chrom[within_range]
                labels1 = BIN_LABELS[chrom, bin1[within_range]]
                labels2 = BIN_LABELS[chrom, bin2[within_range]]
                included = (labels1 >= 0) & (labels2 >= 0)
                eligible_contacts += int(np.count_nonzero(included))
                excluded_contacts += len(included) - int(np.count_nonzero(included))
                pairs = PAIR_CODES[labels1[included], labels2[included]]
                distance_indices = distances[within_range][included] - MIN_DISTANCE_BINS
                counts += np.bincount(
                    distance_indices * len(PAIR_NAMES) + pairs, minlength=COUNT_SIZE
                )
        if row_count == 0:
            raise ValueError("Contact file is empty")
        if counts.sum() != eligible_contacts:
            raise ValueError("Counts across the six classes do not match eligible contact rows")
    except (OSError, ValueError) as error:
        raise ValueError(f"{description}: {error}") from error

    return counts.reshape(DISTANCE_COUNT, len(PAIR_NAMES)), excluded_contacts


def count_batch(task):
    group, filenames = task
    total = np.zeros((DISTANCE_COUNT, len(PAIR_NAMES)), dtype=np.int64)
    excluded = 0
    for filename in filenames:
        counts, excluded_contacts = count_cell(filename)
        total += counts
        excluded += excluded_contacts
    return group, total, excluded, len(filenames)


def write_counts(path, counts, pool_sizes):
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", newline="", dir=path.parent, delete=False
        ) as output:
            temporary = Path(output.name)
            writer = csv.writer(output, delimiter="\t", lineterminator="\n")
            writer.writerow(COUNT_COLUMNS)
            for group, pool_counts in counts.items():
                n_cells = pool_sizes[group]
                for distance_index, row in enumerate(pool_counts):
                    distance_bp = (distance_index + MIN_DISTANCE_BINS) * BIN_SIZE
                    writer.writerows(
                        (*group, n_cells, distance_bp, pair, count)
                        for pair, count in zip(PAIR_NAMES, row)
                    )
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def count_cooler(path, chromosome_lengths, labels):
    import h5py

    counts = np.zeros(COUNT_SIZE, dtype=np.int64)
    accepted_total = 0
    with h5py.File(path, "r") as handle:
        matrix = handle["resolutions/10000"]
        if (
            matrix.attrs["bin-size"] != BIN_SIZE
            # Some derived resolutions dropped the source assembly tag.
            # Their actual coordinates must still match the mm10 bins below.
            or matrix.attrs["genome-assembly"] not in {"mm10", "unknown"}
            or matrix.attrs["storage-mode"] != "symmetric-upper"
        ):
            raise ValueError(f"Unexpected bin size, assembly or storage mode in {path}")
        chromosomes = matrix["chroms/name"].asstr()[:].tolist()
        chrom_offsets = matrix["indexes/chrom_offset"][:]
        pixel_offsets = matrix["indexes/bin1_offset"][:]
        starts = matrix["bins/start"]
        ends = matrix["bins/end"]
        pixels = matrix["pixels"]
        if not np.issubdtype(pixels["count"].dtype, np.integer):
            raise ValueError(f"Expected raw integer contact counts in {path}")
        for label_index, chromosome in enumerate(CHROMOSOMES):
            chrom_index = chromosomes.index(chromosome)
            bin_start, bin_end = map(int, chrom_offsets[chrom_index:chrom_index + 2])
            expected_starts = np.arange(0, chromosome_lengths[label_index], BIN_SIZE)
            expected_ends = np.minimum(expected_starts + BIN_SIZE, chromosome_lengths[label_index])
            if (
                not np.array_equal(starts[bin_start:bin_end], expected_starts)
                or not np.array_equal(ends[bin_start:bin_end], expected_ends)
            ):
                raise ValueError(f"Cooler coordinates disagree with {chromosome} annotation in {path}")

            pixel_start, pixel_end = int(pixel_offsets[bin_start]), int(pixel_offsets[bin_end])
            for start in range(pixel_start, pixel_end, 1_000_000):
                stop = min(start + 1_000_000, pixel_end)
                bin1 = pixels["bin1_id"][start:stop]
                bin2 = pixels["bin2_id"][start:stop]
                distances = bin2 - bin1
                eligible = (
                    (bin2 < bin_end)
                    & (distances >= MIN_DISTANCE_BINS)
                    & (distances <= MAX_DISTANCE_BINS)
                )
                label1 = labels[label_index, bin1[eligible] - bin_start]
                label2 = labels[label_index, bin2[eligible] - bin_start]
                included = (label1 >= 0) & (label2 >= 0)
                pair_codes = PAIR_CODES[label1[included], label2[included]]
                distance_indices = distances[eligible][included] - MIN_DISTANCE_BINS
                weights = pixels["count"][start:stop][eligible][included]
                chunk_total = int(weights.sum(dtype=np.int64))
                if (weights < 0).any() or chunk_total >= 2**53:
                    raise ValueError(f"Raw count outside the supported range in {path}")
                accepted_total += chunk_total
                counts += np.bincount(
                    distance_indices * len(PAIR_NAMES) + pair_codes,
                    weights=weights,
                    minlength=COUNT_SIZE,
                ).astype(np.int64)
    if int(counts.sum(dtype=np.int64)) != accepted_total:
        raise ValueError(f"Total assigned contacts do not match accepted raw counts in {path}")
    return counts.reshape(DISTANCE_COUNT, len(PAIR_NAMES))


def resolve_cooler(root, source_type, age):
    paths = list(root.glob(f"{source_type}.{age}_GSM*.mcool"))
    if len(paths) != 1 or not paths[0].is_file():
        raise ValueError(f"Expected one {source_type}.{age} mcool under {root}")
    return paths[0]


def count_pooled_cooler(task):
    group, path = task
    return group, count_cooler(path, CHROMOSOME_LENGTHS, BIN_LABELS)


def count_pooled_sources(root, sources, chromosome_lengths, labels, worker_count):
    tasks = []
    source_cell_counts = {}
    for row in sources.itertuples(index=False):
        group = POOLED_REGION, row.cell_type, row.age, POOLED_LABEL
        tasks.append((group, resolve_cooler(root, row.source_type, row.age)))
        source_cell_counts[group] = row.n_cells
    if len({path.resolve() for _, path in tasks}) != len(tasks):
        raise ValueError("Each pooled cell-type and age group must have a distinct raw matrix")

    worker_count = min(worker_count, 4, len(tasks))
    print(f"Counting {len(tasks)} pooled raw coolers with {worker_count} workers",
          file=sys.stderr, flush=True)
    counts = {}
    with ProcessPoolExecutor(
        max_workers=worker_count,
        initializer=initialize_worker,
        initargs=(chromosome_lengths, labels),
    ) as workers:
        for group, matrix_counts in workers.map(count_pooled_cooler, tasks):
            counts[group] = matrix_counts
            print(f"{group[1]}\t{group[2]}\tcells={source_cell_counts[group]}\t"
                  f"accepted_contacts={matrix_counts.sum()}", file=sys.stderr, flush=True)
    return counts, source_cell_counts


def check_cooler(task):
    path, age, subset_counts = task
    matrix_counts = count_cooler(path, CHROMOSOME_LENGTHS, BIN_LABELS)
    over = subset_counts > matrix_counts
    if over.any():
        distance_index, pair_index = np.argwhere(over)[0]
        distance = (distance_index + MIN_DISTANCE_BINS) * BIN_SIZE
        pair = PAIR_NAMES[pair_index]
        expected = matrix_counts[distance_index, pair_index]
        actual = subset_counts[distance_index, pair_index]
        raise ValueError(
            f"{age} {distance} bp {pair}: subset count {actual} exceeds "
            f"age-wide raw matrix count {expected} in {path}"
        )
    return path.name, subset_counts.sum(), matrix_counts.sum()


def validate_against_coolers(root, cells, counts, chromosome_lengths, labels, worker_count):
    if "source_type" not in cells.columns:
        raise ValueError("Cooler verification requires source_type in the selected manifest")
    pool_sources = cells[[*POOL_COLUMNS, "source_type"]].drop_duplicates()
    if pool_sources.duplicated(POOL_COLUMNS).any():
        raise ValueError("Each selected pool must have one source_type")
    region_sources = pool_sources[["region", "cell_type", "source_type"]].drop_duplicates()
    if region_sources.duplicated(["region", "cell_type"]).any():
        raise ValueError("Each selected region and cell type must have one source_type")
    tasks = []
    for (source_type, age), pools in pool_sources.groupby(["source_type", "age"], sort=False):
        path = resolve_cooler(root, source_type, age)
        subset = sum(counts[group] for group in pools[POOL_COLUMNS].itertuples(index=False, name=None))
        tasks.append((path, age, subset))

    worker_count = min(worker_count, 4, len(tasks))
    print(
        f"Checking eligible-region raw counts against {len(tasks)} age-wide coolers "
        f"with {worker_count} workers",
        file=sys.stderr,
        flush=True,
    )
    with ProcessPoolExecutor(
        max_workers=worker_count,
        initializer=initialize_worker,
        initargs=(chromosome_lengths, labels),
    ) as workers:
        for name, subset_total, matrix_total in workers.map(check_cooler, tasks):
            print(
                f"{name}\tall {COUNT_SIZE} pair/distance counts pass subset check\t"
                f"subset_total={subset_total}\tmatrix_total={matrix_total}",
                file=sys.stderr,
                flush=True,
            )


def read_existing_counts(path, pool_sizes):
    table = pd.read_csv(
        path, sep="\t", keep_default_na=False,
        dtype={**dict.fromkeys(POOL_COLUMNS, str), "count": np.int64},
    )
    return validate_count_table(table, pool_sizes)


def validate_count_table(table, pool_sizes):
    if not set(COUNT_COLUMNS).issubset(table.columns) or (table["count"] < 0).any():
        raise ValueError("Existing count table is missing fields or has negative counts")
    observed_pools = set(table[POOL_COLUMNS].drop_duplicates().itertuples(index=False, name=None))
    if set(pool_sizes) != observed_pools:
        raise ValueError("Existing count table has unexpected region, cell type, age or pool labels")
    distances = np.arange(MIN_DISTANCE_BINS, MAX_DISTANCE_BINS + 1) * BIN_SIZE
    counts = {}
    for group, rows in table.groupby(POOL_COLUMNS, sort=False):
        if set(rows["n_cells"]) != {pool_sizes[group]}:
            raise ValueError(f"Existing count table has unexpected cell count for {group}")
        dense = rows.pivot(index="distance_bp", columns="pair", values="count")
        if not np.array_equal(dense.index, distances) or set(dense.columns) != set(PAIR_NAMES):
            raise ValueError(f"Existing count table has incomplete distance/pair labels for {group}")
        if dense.isna().any().any():
            raise ValueError(f"Existing count table has missing distance/pair counts for {group}")
        counts[group] = dense.loc[:, list(PAIR_NAMES)].to_numpy(dtype=np.int64)
    return counts


def count_selected_cells(cells, pool_sizes, worker_count, chromosome_lengths, labels):
    tasks = []
    remaining = {}
    for group, pool in cells.groupby(POOL_COLUMNS, sort=False):
        filenames = pool["file"].tolist()
        remaining[group[:2]] = remaining.get(group[:2], 0) + len(filenames)
        tasks.extend(
            (group, filenames[start:start + CELLS_PER_TASK])
            for start in range(0, len(filenames), CELLS_PER_TASK)
        )

    counts = {
        group: np.zeros((DISTANCE_COUNT, len(PAIR_NAMES)), dtype=np.int64) for group in pool_sizes
    }
    excluded_contacts = 0
    completed_cells = 0
    next_progress = 500
    print(
        f"Counting {len(cells)} nuclei across {len(remaining)} region and cell type groups "
        f"using {worker_count} workers",
        file=sys.stderr,
        flush=True,
    )
    with ProcessPoolExecutor(
        max_workers=worker_count,
        initializer=initialize_worker,
        initargs=(chromosome_lengths, labels),
    ) as workers:
        for group, pool_counts, excluded, n_cells in workers.map(count_batch, tasks):
            counts[group] += pool_counts
            excluded_contacts += excluded
            completed_cells += n_cells
            remaining[group[:2]] -= n_cells
            if remaining[group[:2]] == 0:
                print(
                    f"Counted {group[0]} / {group[1]} ({completed_cells}/{len(cells)} nuclei processed)",
                    file=sys.stderr,
                    flush=True,
                )
            if completed_cells >= next_progress:
                print(f"Processed {completed_cells}/{len(cells)} nuclei", file=sys.stderr, flush=True)
                next_progress += 500

    print(f"Excluded tie contacts: {excluded_contacts}", file=sys.stderr, flush=True)
    return counts


def report_coverage(counts, pool_sizes, single_candidate):
    coverage = {}
    for group, pool_counts in counts.items():
        denominator = pool_counts.sum(axis=1)
        pool_covered = denominator >= MIN_CONTACTS_PER_POOL
        candidate = group[:2]
        if candidate in coverage:
            coverage[candidate] &= pool_covered
        else:
            coverage[candidate] = pool_covered
        if single_candidate:
            print(
                f"{group[2]}\t{group[3]}\tcells={pool_sizes[group]}\t"
                f"contacts={denominator.sum()}\t"
                f"distances_ge_{MIN_CONTACTS_PER_POOL}={pool_covered.sum()}",
                file=sys.stderr,
            )
    common_counts = {candidate: int(covered.sum()) for candidate, covered in coverage.items()}
    for (region, cell_type), common in common_counts.items():
        print(
            f"{region}\t{cell_type}\tcommon_10kb_distances={common}/{DISTANCE_COUNT}",
            file=sys.stderr,
            flush=True,
        )
    return sum(common >= MIN_COMMON_DISTANCES for common in common_counts.values())


def read_previous_pooled_counts(path):
    fields = [
        "cell_type", "age", "n_cells", "distance_width_bp", "distance_start_bp",
        "distance_end_bp", "pair", "count",
    ]
    table = pd.read_csv(
        path, sep="\t", usecols=fields, keep_default_na=False,
        dtype={
            "cell_type": str, "age": str, "n_cells": np.int64, "distance_width_bp": np.int64,
            "pair": str, "count": np.int64,
        },
    )
    if table.empty or table["cell_type"].eq("").any() or (table["n_cells"] <= 0).any():
        raise ValueError("Previous pooled table has empty groups or invalid nucleus counts")
    if (
        not table["distance_width_bp"].eq(BIN_SIZE).all()
        or not table["distance_end_bp"].eq(table["distance_start_bp"]).all()
    ):
        raise ValueError("Previous pooled table must contain exact 10 kb distances")
    table = table.rename(columns={"distance_start_bp": "distance_bp"})
    table["region"] = POOLED_REGION
    table["pool"] = POOLED_LABEL
    sizes = table[[*POOL_COLUMNS, "n_cells"]].drop_duplicates()
    if sizes.duplicated(POOL_COLUMNS).any():
        raise ValueError("Previous pooled table has conflicting nucleus counts within a group")
    if not sizes.groupby("cell_type")["age"].apply(lambda ages: set(ages) == set(AGES)).all():
        raise ValueError("Previous pooled table must contain both ages for every cell type")
    pool_sizes = sizes.set_index(POOL_COLUMNS)["n_cells"].to_dict()
    return validate_count_table(table, pool_sizes), pool_sizes


def canonical_cell_type(label):
    return re.sub(r"[^a-z0-9]+", "", label.lower())


def read_archive_tasks(root, metadata_path, previous_types):
    fields = ["cell", "cell_type", "age"]
    metadata = pd.read_csv(
        metadata_path, sep="\t", usecols=fields, dtype=str, keep_default_na=False,
    )
    if metadata.empty or metadata.eq("").any().any() or metadata["cell"].duplicated().any():
        raise ValueError("Archive metadata contains empty fields or duplicated nucleus IDs")
    if not metadata["age"].isin(AGES).all():
        raise ValueError("Archive metadata must use only the two requested ages")

    labels = {}
    for label in metadata["cell_type"].unique():
        labels.setdefault(canonical_cell_type(label), set()).add(label)
    cell_metadata = metadata.set_index("cell")[["cell_type", "age"]].apply(tuple, axis=1).to_dict()

    duplicates = {canonical_cell_type(label) for label in previous_types}
    tasks = []
    samples = set()
    groups = set()
    for path in root.glob("*.contact.tsv.gz.tar.gz"):
        match = ARCHIVE_NAME.fullmatch(path.name)
        if match is None or not path.is_file():
            raise ValueError(f"Invalid contact archive in {root}: {path.name}")
        gsm, source_type, age = match.group("gsm", "source_type", "age")
        key = canonical_cell_type(source_type)
        possible_labels = labels.get(key, set())
        if len(possible_labels) != 1:
            raise ValueError(f"{gsm}: expected one metadata label for {source_type}, got {possible_labels}")
        label = next(iter(possible_labels))
        group = POOLED_REGION, label, age, POOLED_LABEL
        if key in duplicates or gsm in samples or group in groups:
            raise ValueError(f"{gsm}: archive duplicates an existing group or sample")
        tasks.append((group, gsm, path, path.stat().st_size))
        samples.add(gsm)
        groups.add(group)
    if not tasks:
        raise ValueError(f"No matching contact archives in {root}")
    for label in {group[1] for group in groups}:
        if {group[2] for group in groups if group[1] == label} != set(AGES):
            raise ValueError(f"Both ages must be present for new cell type {label}")
    tasks.sort(key=lambda row: (-row[3], row[1]))
    return [(group, gsm, path) for group, gsm, path, _ in tasks], cell_metadata


def initialize_archive_worker(chromosome_lengths, labels, cell_metadata):
    global ARCHIVE_CELL_METADATA
    initialize_worker(chromosome_lengths, labels)
    ARCHIVE_CELL_METADATA = cell_metadata


def count_contact_archive(task):
    group, gsm, path = task
    archive_cells = set()
    counts = np.zeros((DISTANCE_COUNT, len(PAIR_NAMES)), dtype=np.int64)
    excluded = 0
    expected = group[1:3]
    # The downloaded GEO files have two gzip wrappers around the tar stream;
    # each regular tar member is itself a compressed contact TSV.
    try:
        with gzip.open(path, "rb") as outer:
            with gzip.GzipFile(fileobj=outer, mode="rb") as inner:
                with tarfile.open(fileobj=inner, mode="r|") as archive:
                    for member in archive:
                        if member.isdir():
                            continue
                        name = Path(member.name).name
                        if not member.isfile() or not name.endswith(CONTACT_SUFFIX):
                            raise ValueError(f"Unexpected tar member: {member.name}")
                        cell = name[:-len(CONTACT_SUFFIX)]
                        if cell in archive_cells:
                            raise ValueError(f"Duplicated nucleus {cell}")
                        observed = ARCHIVE_CELL_METADATA.get(cell)
                        if observed != expected:
                            raise ValueError(f"Nucleus {cell} mapped to {observed}; expected {expected}")
                        handle = archive.extractfile(member)
                        if handle is None:
                            raise ValueError(f"Unable to read tar member: {member.name}")
                        with handle:
                            cell_counts, excluded_contacts = count_contact(handle, name)
                        counts += cell_counts
                        excluded += excluded_contacts
                        archive_cells.add(cell)
                        if len(archive_cells) % 200 == 0:
                            print(f"{gsm}\t{group[1]}\t{group[2]}\t{len(archive_cells)} nuclei processed",
                                  file=sys.stderr, flush=True)
                # Read to EOF so gzip validates the trailers on both compression layers.
                while inner.read(1 << 20):
                    pass
            while outer.read(1 << 20):
                pass
    except (OSError, EOFError, ValueError, tarfile.TarError) as error:
        raise ValueError(f"{path}: {error}") from error
    if not archive_cells:
        raise ValueError(f"{path}: archive has no nuclei")
    return group, gsm, counts, excluded, archive_cells


def count_pooled_archives(args, chromosome_lengths, labels):
    counts, pool_sizes = read_previous_pooled_counts(args.existing_pooled_counts)
    previous_types = {group[1] for group in counts}
    tasks, metadata = read_archive_tasks(args.archive_root, args.cells, previous_types)
    worker_count = min(args.workers, len(tasks))
    print(f"Counting {len(tasks)} doubly compressed contact archives with {worker_count} workers",
          file=sys.stderr, flush=True)
    observed_cells = set()
    excluded = 0
    with ProcessPoolExecutor(
        max_workers=worker_count,
        initializer=initialize_archive_worker,
        initargs=(chromosome_lengths, labels, metadata),
    ) as workers:
        pending = [workers.submit(count_contact_archive, task) for task in tasks]
        for index, future in enumerate(as_completed(pending), 1):
            group, gsm, archive_counts, archive_excluded, cells = future.result()
            if observed_cells.intersection(cells):
                raise ValueError(f"{gsm}: nuclei duplicated across archives")
            observed_cells.update(cells)
            counts[group] = archive_counts
            pool_sizes[group] = len(cells)
            excluded += archive_excluded
            print(f"{index}/{len(tasks)}\t{gsm}\t{group[1]}\t{group[2]}\t"
                  f"cells={len(cells)}\taccepted_contacts={archive_counts.sum()}",
                  file=sys.stderr, flush=True)
    print(f"New nuclei: {len(observed_cells)}; tie-excluded contacts: {excluded}",
          file=sys.stderr, flush=True)
    passing = report_coverage(counts, pool_sizes, False)
    print(f"10 kb pooled coverage passed in {passing}/{len(counts) // len(AGES)} cell types",
          file=sys.stderr, flush=True)
    write_counts(args.output, counts, pool_sizes)
    return 0


def run(args):
    chromosome_lengths, labels = read_annotation(args.bins)
    if args.pooled_archives:
        return count_pooled_archives(args, chromosome_lengths, labels)
    if args.pooled:
        sources = read_pooled_sources(args.cells)
        counts, source_cell_counts = count_pooled_sources(
            args.mcool_root, sources, chromosome_lengths, labels, args.workers
        )
        passing_groups = report_coverage(counts, source_cell_counts, False)
        print(f"10 kb pooled coverage passed in {passing_groups}/{sources['cell_type'].nunique()} cell types",
              file=sys.stderr, flush=True)
        write_counts(args.output, counts, source_cell_counts)
        return 0

    cells = read_manifest(args.cells, args.rank)
    pool_sizes = cells.groupby(POOL_COLUMNS, sort=False).size().to_dict()
    if args.check_existing_counts is not None:
        counts = read_existing_counts(args.check_existing_counts, pool_sizes)
        validate_against_coolers(args.mcool_root, cells, counts, chromosome_lengths, labels, args.workers)
        return 0

    counts = count_selected_cells(cells, pool_sizes, args.workers, chromosome_lengths, labels)
    passing_groups = report_coverage(counts, pool_sizes, not args.all)
    if args.all:
        print(
            f"10 kb coverage passed in {passing_groups}/{cells['candidate_rank'].nunique()} groups",
            file=sys.stderr,
            flush=True,
        )
    if args.mcool_root is not None and (args.all or passing_groups > 0):
        validate_against_coolers(args.mcool_root, cells, counts, chromosome_lengths, labels, args.workers)
    write_counts(args.output, counts, pool_sizes)
    return 0 if args.all or passing_groups > 0 else 3


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", required=True, type=Path,
                        help="Per-cell, pooled source or archive nucleus metadata TSV")
    parser.add_argument("--bins", required=True, type=Path)
    scope = parser.add_mutually_exclusive_group(required=True)
    scope.add_argument("--rank", type=int)
    scope.add_argument("--all", action="store_true", help="Count every eligible region and cell type")
    scope.add_argument("--pooled", action="store_true", help="Count each all-brain cell-type and age cooler")
    scope.add_argument("--pooled-archives", action="store_true",
                       help="Count GEO contact archives and include previously pooled counts")
    parser.add_argument("--archive-root", type=Path)
    parser.add_argument("--existing-pooled-counts", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--mcool-root", type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--output", type=Path)
    mode.add_argument("--check-existing-counts", type=Path)
    args = parser.parse_args()
    if (args.rank is not None and args.rank < 1) or args.workers < 1:
        parser.error("--rank and --workers must be positive integers")
    if args.check_existing_counts is not None and args.mcool_root is None:
        parser.error("--check-existing-counts requires --mcool-root")
    if args.pooled and (args.mcool_root is None or args.output is None):
        parser.error("--pooled requires --mcool-root and --output")
    if args.pooled_archives and (
        args.archive_root is None or not args.archive_root.is_dir()
        or args.existing_pooled_counts is None or args.output is None
    ):
        parser.error("--pooled-archives requires --archive-root, --existing-pooled-counts and --output")
    try:
        return run(args)
    except (OSError, ValueError, KeyError) as error:
        print(f"Contact counting failed: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
