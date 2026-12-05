"""Read-only V4 RF feature contract check for one explicit V5 cell dataset."""
import json

import numpy as np
import pandas as pd

from common import context, load_dataset, sha
from rf_features import features


def validate_features(ctx):
    obj = load_dataset(str(ctx.dataset), str(ctx.v4_code), str(ctx.schema))
    matrix, names = features(obj, ctx.v4_code)
    cohort = pd.read_csv(ctx.cohort, sep="\t")
    assert matrix.shape == (len(obj["gene_ids"]), 72)
    assert len(obj["gene_ids"]) == len(set(obj["gene_ids"]))
    assert cohort.gene_id.is_unique
    assert set(cohort.gene_id).issubset(set(obj["gene_ids"]))
    positions = cohort.dataset_index.astype(int).tolist()
    assert len(set(positions)) == len(cohort)
    assert [obj["gene_ids"][i] for i in positions] == cohort.gene_id.tolist()
    assert obj["labels"][positions].tolist() == cohort.label.tolist()
    assert np.isfinite(matrix[positions]).all()
    return dict(status="passed", celltype=ctx.cell, genes=len(cohort),
                feature_count=len(names), feature_names=names,
                dataset_sha256=sha(ctx.dataset), schema_sha256=sha(ctx.schema),
                v4_rf_source_sha256=sha(ctx.v4_code / "vendor/dataset_io.py"))


def main():
    result = validate_features(context())
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
