#!/usr/bin/env python3
"""Count 10 kb autosomal trans contacts for pooled cell-type and age groups."""

import argparse
import csv
import gzip
import importlib.util
import sys
import tarfile
import tempfile
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


def load_cis_helpers(path):
    spec = importlib.util.spec_from_file_location("pooled_contact_inputs", path)
    if spec is None or spec.loader is None:
        raise ValueError(f"Could not import input helpers from {path}")
    module = importlib.util.module_from_spec(spec)
    prior_setting = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = prior_setting
    return module


def initialize_worker(helper_path, chromosome_lengths, labels, expected_cells=None):
    global CIS, CHROMOSOME_LENGTHS, BIN_LABELS, EXPECTED_CELLS
    CIS = load_cis_helpers(helper_path)
    CHROMOSOME_LENGTHS = chromosome_lengths
    BIN_LABELS = labels
    EXPECTED_CELLS = expected_cells


def empty_counts():
    return np.zeros(len(CIS.PAIR_NAMES), dtype=np.int64)


def count_cooler(task):
    cell_type, age, path, n_cells = task
    counts = empty_counts()
    accepted = 0
    with h5py.File(path, "r") as handle:
        matrix = handle["resolutions/10000"]
        if (
            matrix.attrs.get("bin-size") != CIS.BIN_SIZE
            or matrix.attrs.get("genome-assembly") not in {"mm10", "unknown"}
            or matrix.attrs.get("storage-mode") != "symmetric-upper"
        ):
            raise ValueError(f"{path}: unexpected Cooler bin size, genome, or storage mode")

        chromosomes = matrix["chroms/name"].asstr()[:].tolist()
        offsets = matrix["indexes/chrom_offset"][:]
        pixel_offsets = matrix["indexes/bin1_offset"][:]
        starts = matrix["bins/start"][:]
        ends = matrix["bins/end"][:]
        pixels = matrix["pixels"]
        n_bins = len(starts)
        n_pixels = len(pixels["count"])
        if (
            len(ends) != n_bins
            or len(offsets) != len(chromosomes) + 1
            or offsets[0] != 0 or offsets[-1] != n_bins
            or np.any(np.diff(offsets) < 0)
            or len(pixel_offsets) != n_bins + 1
            or pixel_offsets[0] != 0 or pixel_offsets[-1] != n_pixels
            or np.any(np.diff(pixel_offsets) < 0)
            or len(pixels["bin1_id"]) != n_pixels or len(pixels["bin2_id"]) != n_pixels
            or not np.issubdtype(pixels["count"].dtype, np.integer)
        ):
            raise ValueError(f"{path}: inconsistent Cooler indexes or noninteger raw count")

        labels = np.full(n_bins, -1, dtype=np.int8)
        intervals = []
        for index, chromosome in enumerate(CIS.CHROMOSOMES):
            chrom_index = chromosomes.index(chromosome)
            left, right = map(int, offsets[chrom_index:chrom_index + 2])
            length = CHROMOSOME_LENGTHS[index]
            expected_starts = np.arange(0, length, CIS.BIN_SIZE)
            expected_ends = np.minimum(expected_starts + CIS.BIN_SIZE, length)
            if (
                not np.array_equal(starts[left:right], expected_starts)
                or not np.array_equal(ends[left:right], expected_ends)
            ):
                raise ValueError(f"{path}: 10 kb coordinates disagree for {chromosome}")
            labels[left:right] = BIN_LABELS[index, :right - left]
            intervals.append((left, right))

        for left, right in intervals:
            pixel_start, pixel_end = map(int, pixel_offsets[[left, right]])
            for start in range(pixel_start, pixel_end, 1_000_000):
                stop = min(start + 1_000_000, pixel_end)
                bin1 = pixels["bin1_id"][start:stop]
                bin2 = pixels["bin2_id"][start:stop]
                if (
                    (bin1 < left).any() or (bin1 >= right).any()
                    or (bin2 < bin1).any() or (bin2 >= n_bins).any()
                ):
                    raise ValueError(f"{path}: invalid symmetric-upper pixel index")
                trans = bin2 >= right
                label1 = labels[bin1]
                label2 = labels[bin2]
                keep = trans & (label1 >= 0) & (label2 >= 0)
                if not keep.any():
                    continue
                weights = pixels["count"][start:stop][keep]
                if (weights < 0).any():
                    raise ValueError(f"{path}: negative raw count")
                chunk_total = int(weights.sum(dtype=np.int64))
                if chunk_total < 0 or chunk_total >= 2**53:
                    raise ValueError(f"{path}: raw count outside supported integer range")
                accepted += chunk_total
                pairs = CIS.PAIR_CODES[label1[keep], label2[keep]]
                counts += np.bincount(
                    pairs, weights=weights, minlength=len(CIS.PAIR_NAMES)
                ).astype(np.int64)
    return cell_type, age, int(n_cells), Path(path).name, counts, accepted


def count_nucleus(source, name):
    counts = empty_counts()
    accepted = 0
    row_count = 0
    with pd.read_csv(
        source, sep="\t", header=None, dtype=CIS.CONTACT_FIELDS,
        keep_default_na=False, chunksize=CIS.CHUNK_SIZE, compression="gzip",
    ) as reader:
        for chunk in reader:
            if len(chunk.columns) != len(CIS.CONTACT_FIELDS):
                raise ValueError(f"{name}: expected eight contact columns")
            row_count += len(chunk)
            if chunk[1].eq("").any() or chunk[5].eq("").any():
                raise ValueError(f"{name}: blank chromosome")
            chr1 = pd.Categorical(chunk[1], categories=CIS.CHROMOSOMES).codes
            chr2 = pd.Categorical(chunk[5], categories=CIS.CHROMOSOMES).codes
            pos1, pos2 = chunk[2].to_numpy(), chunk[6].to_numpy()
            if (
                (pos1 < 0).any() or (pos2 < 0).any()
                or ((chr1 >= 0) & (pos1 >= CHROMOSOME_LENGTHS[chr1])).any()
                or ((chr2 >= 0) & (pos2 >= CHROMOSOME_LENGTHS[chr2])).any()
            ):
                raise ValueError(f"{name}: anchor outside its chromosome")
            trans = (chr1 >= 0) & (chr2 >= 0) & (chr1 != chr2)
            label1 = BIN_LABELS[chr1[trans], pos1[trans] // CIS.BIN_SIZE]
            label2 = BIN_LABELS[chr2[trans], pos2[trans] // CIS.BIN_SIZE]
            keep = (label1 >= 0) & (label2 >= 0)
            accepted += int(np.count_nonzero(keep))
            pairs = CIS.PAIR_CODES[label1[keep], label2[keep]]
            counts += np.bincount(pairs, minlength=len(CIS.PAIR_NAMES))
    if row_count == 0:
        raise ValueError(f"{name}: empty contact file")
    return counts, accepted


def count_archive(task):
    group, gsm, path = task
    cell_type, age = group[1:3]
    expected = EXPECTED_CELLS[cell_type, age]
    observed = set()
    counts = empty_counts()
    accepted = 0
    # Two archive gzip layers wrap the tar. Each tar member is a gzip contact TSV.
    try:
        with gzip.open(path, "rb") as outer:
            with gzip.GzipFile(fileobj=outer, mode="rb") as inner:
                with tarfile.open(fileobj=inner, mode="r|") as archive:
                    for member in archive:
                        if member.isdir():
                            continue
                        name = Path(member.name).name
                        if not member.isfile() or not name.endswith(CIS.CONTACT_SUFFIX):
                            raise ValueError(f"Unexpected archive member {member.name}")
                        nucleus = name[:-len(CIS.CONTACT_SUFFIX)]
                        if nucleus not in expected or nucleus in observed:
                            raise ValueError(f"Unexpected or duplicated nucleus {nucleus}")
                        stream = archive.extractfile(member)
                        if stream is None:
                            raise ValueError(f"Unreadable archive member {member.name}")
                        with stream:
                            cell_counts, cell_total = count_nucleus(stream, name)
                        counts += cell_counts
                        accepted += cell_total
                        observed.add(nucleus)
                        if len(observed) % 200 == 0:
                            print(f"{gsm} {cell_type} {age}: {len(observed)}/{len(expected)} nuclei",
                                  file=sys.stderr, flush=True)
                while inner.read(1 << 20):
                    pass
            while outer.read(1 << 20):
                pass
    except (OSError, EOFError, tarfile.TarError, ValueError) as error:
        raise ValueError(f"{path}: {error}") from error
    if observed != expected:
        missing = sorted(expected - observed)
        raise ValueError(f"{path}: missing {len(missing)} metadata nuclei; examples={missing[:5]}")
    return cell_type, age, len(observed), gsm, counts, accepted


def collect_results(worker, tasks, worker_count, worker_args, label, results):
    worker_count = min(worker_count, len(tasks))
    print(f"Counting {len(tasks)} {label} with {worker_count} workers", file=sys.stderr, flush=True)
    with ProcessPoolExecutor(
        max_workers=worker_count, initializer=initialize_worker, initargs=worker_args,
    ) as pool:
        pending = [pool.submit(worker, task) for task in tasks]
        for index, future in enumerate(as_completed(pending), 1):
            cell_type, age, n_cells, source, counts, accepted = future.result()
            if (
                (cell_type, age) in results or n_cells <= 0 or (counts < 0).any()
                or int(counts.sum(dtype=np.int64)) != accepted
            ):
                raise ValueError(f"{source}: duplicated group or trans counts failed conservation")
            results[cell_type, age] = (n_cells, counts, accepted)
            print(f"{index}/{len(tasks)}\t{source}\t{cell_type}\t{age}\t"
                  f"n_cells={n_cells}\ttotal_trans_count={accepted}", file=sys.stderr, flush=True)


def write_results(path, results, helpers):
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", newline="", dir=path.parent, delete=False
        ) as output:
            temporary = Path(output.name)
            writer = csv.writer(output, delimiter="\t", lineterminator="\n")
            writer.writerow((
                "cell_type", "age", "n_cells", "pair", "trans_count", "total_trans_count",
            ))
            for cell_type in sorted({cell_type for cell_type, _ in results}):
                for age in helpers.AGES:
                    n_cells, counts, accepted = results[cell_type, age]
                    writer.writerows(
                        (cell_type, age, n_cells, pair, int(count), accepted)
                        for pair, count in zip(helpers.PAIR_NAMES, counts)
                    )
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def run(args):
    helpers = load_cis_helpers(args.cis_counter)
    chromosome_lengths, labels = helpers.read_annotation(args.bins)
    sources = helpers.read_pooled_sources(args.cooler_sources)
    prior_types = set(sources["cell_type"])
    if (
        len(sources) != 20 or len(prior_types) != 10
        or int(sources["n_cells"].sum()) != 16_939
    ):
        raise ValueError("Original cohort must contain 20 Coolers, 10 cell types, and 16,939 nuclei")

    cooler_tasks = [
        (entry.cell_type, entry.age,
         helpers.resolve_cooler(args.mcool_root, entry.source_type, entry.age), entry.n_cells)
        for entry in sources.itertuples(index=False)
    ]
    if len({entry[2].resolve() for entry in cooler_tasks}) != len(cooler_tasks):
        raise ValueError("Each original cell-type and age group must have a distinct Cooler")
    archive_tasks, metadata = helpers.read_archive_tasks(args.archive_root, args.archive_metadata, prior_types)
    archive_groups = {group[1:3] for group, _, _ in archive_tasks}
    expected_cells = defaultdict(set)
    for nucleus, group in metadata.items():
        if group in archive_groups:
            expected_cells[group].add(nucleus)
    if (
        len(archive_tasks) != 26 or len({group[0] for group in archive_groups}) != 13
        or set(expected_cells) != archive_groups or sum(map(len, expected_cells.values())) != 11_618
    ):
        raise ValueError("Additional cohort must contain 26 archives, 13 cell types, and 11,618 nuclei")

    results = {}
    init = (args.cis_counter, chromosome_lengths, labels)
    collect_results(count_cooler, cooler_tasks, args.cooler_workers, init,
                    "raw 10 kb Coolers", results)
    collect_results(count_archive, archive_tasks, args.archive_workers, (*init, expected_cells),
                    "whole-cell contact archives", results)
    n_nuclei = sum(n_cells for n_cells, _, _ in results.values())
    if len(results) != 46 or n_nuclei != 28_557:
        raise ValueError(f"Unexpected observed cohort: {len(results)} groups, {n_nuclei} nuclei")
    write_results(args.output, results, helpers)
    total = sum(accepted for _, _, accepted in results.values())
    print(f"Verified {len(results)} groups, {n_nuclei:,} nuclei, {total:,} valid trans contacts",
          file=sys.stderr, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("cis-counter", "bins", "cooler-sources", "archive-metadata",
                   "mcool-root", "archive-root", "output"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    parser.add_argument("--cooler-workers", type=int, default=4)
    parser.add_argument("--archive-workers", type=int, default=8)
    args = parser.parse_args()
    if args.cooler_workers < 1 or args.archive_workers < 1:
        parser.error("Worker counts must be positive")
    try:
        run(args)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"Trans counting failed: {error}\n")


if __name__ == "__main__":
    main()
