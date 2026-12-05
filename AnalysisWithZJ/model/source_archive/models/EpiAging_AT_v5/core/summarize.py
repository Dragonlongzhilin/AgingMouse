"""Summarize independent V5 test OOF and paired V4 Full predictions."""
import json
from datetime import datetime, timezone
from common import *
from prepare_splits import validate_splits

def metrics(frame):
    return core.evaluate_predictions(frame.true_label.to_numpy(),
                                     frame.pred_label.to_numpy(),
                                     frame[["prob_unchanged", "prob_up", "prob_down"]].to_numpy())

def main():
    setup()
    check_execution()
    validate_splits()
    summary = ROOT / "summary"
    summary.mkdir(parents=True, exist_ok=True)
    new_parts, old_parts, rows, gaps = [], [], [], []
    for fold in range(1, 6):
        out = fold_path(fold)
        val = json.loads((out / "validation_metrics.json").read_text())
        test = json.loads((out / "test_metrics.json").read_text())
        receipt = json.loads((out / "test_evaluation_receipt.json").read_text())
        assert receipt["predictions_sha256"] == sha(out / "test_predictions.tsv.gz")
        assert receipt["metrics_sha256"] == sha(out / "test_metrics.json")
        assert receipt["checkpoint_sha256"] == val["checkpoint_sha256"]
        assert test["evaluation"] == "test_independent_of_checkpoint_selection"
        new = pd.read_csv(out / "test_predictions.tsv.gz", sep="\t")
        old = pd.read_csv(V4_FULL / f"fold_{fold:02d}/predictions.tsv.gz", sep="\t")
        assert new.gene_id.tolist() == read_role(fold, "test").gene_id.tolist()
        assert set(new.gene_id) == set(old.gene_id)
        old = old.set_index("gene_id").loc[new.gene_id].reset_index()
        assert new.true_label.tolist() == old.true_label.tolist()
        assert all(abs(metrics(new)[key] - test[key]) < 1e-12
                   for key in ("acc", "macro_f1", "balanced_acc"))
        history = pd.read_csv(out / "history.tsv", sep="\t")
        best = int(history.loc[history.val_macro_f1.idxmax(), "epoch"])
        assert best == val["best_epoch"]
        for name, frame in (("V4", old), ("V5", new)):
            scores = metrics(frame)
            rows.append(dict(fold=fold, model=name, n=len(frame), acc=scores["acc"],
                             macro_f1=scores["macro_f1"], balanced_acc=scores["balanced_acc"]))
        gaps.append(dict(fold=fold, best_epoch=best, stop_epoch=val["stop_epoch"],
                         stop_reason=val["stop_reason"], train_loss_best=float(history.loc[
                             history.epoch == best, "train_loss"].iloc[0]),
                         train_loss_stop=float(history.train_loss.iloc[-1]),
                         validation_loss_best=float(history.loc[
                             history.epoch == best, "val_loss"].iloc[0]),
                         validation_loss_stop=float(history.val_loss.iloc[-1]),
                         validation_macro_f1=val["macro_f1"],
                         test_macro_f1=test["macro_f1"],
                         validation_minus_test_macro_f1=val["macro_f1"] - test["macro_f1"],
                         train_n=val["train_n"], validation_n=val["validation_n"], test_n=len(new)))
        new_parts.append(new)
        old_parts.append(old)
    v5 = pd.concat(new_parts, ignore_index=True)
    v4old = pd.concat(old_parts, ignore_index=True)
    assert len(v5) == len(v4old) == len(read_cohort()) and v5.gene_id.is_unique
    assert set(v5.gene_id) == set(read_cohort().gene_id)
    v5m, v4m = metrics(v5), metrics(v4old)
    for name, result in (("V4", v4m), ("V5", v5m)):
        rows.append(dict(fold="pooled", model=name, n=len(v5), acc=result["acc"],
                         macro_f1=result["macro_f1"], balanced_acc=result["balanced_acc"]))
    table = pd.DataFrame(rows)
    write_tsv(summary / "fold_summary.tsv", table)
    write_tsv(summary / "validation_test_gap.tsv", pd.DataFrame(gaps))
    write_tsv(summary / "test_oof_predictions.tsv.gz", v5)
    paired = pd.DataFrame(dict(gene_id=v5.gene_id, fold=v5.fold, true_label=v5.true_label,
                               v4_pred_label=v4old.pred_label, v5_pred_label=v5.pred_label))
    paired["v4_correct"] = paired.v4_pred_label.eq(paired.true_label)
    paired["v5_correct"] = paired.v5_pred_label.eq(paired.true_label)
    write_tsv(summary / "v4_v5_paired_predictions.tsv.gz", paired)
    comparisons = []
    for fold in list(range(1, 6)) + ["pooled"]:
        left = table[(table.fold == fold) & (table.model == "V4")].iloc[0]
        right = table[(table.fold == fold) & (table.model == "V5")].iloc[0]
        comparisons.append(dict(fold=fold, n=int(right.n),
                                v4_acc=left.acc, v5_acc=right.acc, delta_acc=right.acc-left.acc,
                                v4_macro_f1=left.macro_f1, v5_macro_f1=right.macro_f1,
                                delta_macro_f1=right.macro_f1-left.macro_f1,
                                v4_balanced_acc=left.balanced_acc,
                                v5_balanced_acc=right.balanced_acc,
                                delta_balanced_acc=right.balanced_acc-left.balanced_acc))
    write_tsv(summary / "v4_v5_comparison.tsv", pd.DataFrame(comparisons))
    write_json(summary / "pooled_confusion_matrices.json",
               dict(v4=v4m["confusion_matrix"], v5=v5m["confusion_matrix"],
                    label_order=["unchanged", "up", "down"]))
    write_json(summary / "pooled_metrics.json", dict(v4=v4m, v5=v5m))
    transitions = paired.groupby(["v4_correct", "v5_correct"]).size().to_dict()
    report = [
        f"# V5 {CELL} Full",
        "",
        f"Generated: {datetime.now(timezone.utc).isoformat()}",
        f"Protocol: {PROTOCOL}",
        "V4 scores are development held-out scores; V5 scores use independent outer test.",
        "",
        f"V4 pooled: Accuracy {v4m['acc']:.6f}, Macro-F1 {v4m['macro_f1']:.6f}, balanced accuracy {v4m['balanced_acc']:.6f}.",
        f"V5 pooled: Accuracy {v5m['acc']:.6f}, Macro-F1 {v5m['macro_f1']:.6f}, balanced accuracy {v5m['balanced_acc']:.6f}.",
        f"V5 minus V4 Macro-F1: {v5m['macro_f1'] - v4m['macro_f1']:+.6f}.",
        f"Paired correctness (V4 wrong/V5 wrong): {transitions.get((False, False), 0)}.",
        f"Paired correctness (V4 wrong/V5 correct): {transitions.get((False, True), 0)}.",
        f"Paired correctness (V4 correct/V5 wrong): {transitions.get((True, False), 0)}.",
        f"Paired correctness (V4 correct/V5 correct): {transitions.get((True, True), 0)}.",
        "",
        "The performance difference combines independent test selection and reduced training size.",
        "Gene-level outer folds may share genomic bins; chromosome-level generalization is not established.",
        "",
    ]
    (summary / "REPORT.md").write_text("\n".join(report))
    print(json.dumps(dict(v4=v4m, v5=v5m, paired_transitions={
        f"{a}_{b}": n for (a, b), n in transitions.items()})), flush=True)

if __name__ == "__main__":
    main()
