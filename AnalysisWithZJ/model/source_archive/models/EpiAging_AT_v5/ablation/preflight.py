"""Read-only audit of all 30 frozen V5 Full cells."""
import json

from common import CELLS, check_static, verify_full_cell


def main():
    check_static()
    results = []
    for cell in CELLS:
        result = verify_full_cell(cell, check_dataset=False)
        results.append(result)
        print(json.dumps(result, sort_keys=True), flush=True)
    assert len(results) == 30
    assert sum(item["full_checkpoints"] for item in results) == 150
    assert sum(item["full_test_receipts"] for item in results) == 150
    assert sum(item["genes"] for item in results) == 67725
    print(json.dumps(dict(status="passed", cells=30, folds=150,
                          genes=67725, masking_existing=0),
                     sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
