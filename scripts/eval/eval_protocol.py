"""Corrected end-to-end evaluation protocol (Stage 1 -> Stage 2 -> Stage 3).

Fixes the problems of eval_stage3_e2e.py (which is kept unchanged for reproducing the
historical numbers of results/deney_raporu.md):

  1. DEV / TEST separation: every choice (tau, method) is made on DEV only; TEST is
     reported once, at the DEV-selected setting.
  2. ChEBI ablation: ChEBI imports KEGG names, so most KEGG-derived test queries are
     literally present in recon3d_chebi_synonyms.json. Three modes are evaluated:
        full    - dictionary as built (measures "query is in the dictionary" case)
        holdout - every synonym whose normalized text equals an evaluated query is removed
                  (measures generalisation to names the dictionary does not contain)
        off     - no ChEBI layer at all
  3. Duplicate queries: a second name for ~15% of metabolites exposes the cost of the
     1-to-1 constraint in Hungarian assignment; greedy+threshold is reported alongside.
  4. Metrics: top-1 ECE (per query, decoys included) instead of pair-level ECE only;
     precision = correct / all assigned (decoys included); Wilson 95% intervals.
  5. Calibrators compared (choice made on DEV by out-of-fold top-1 Brier score):
        val_pointwise      - historical: pointwise LR on Recon3D val queries, all of which have
                             a true match (never sees "no correct candidate")
        dev_pointwise      - same LR, fit on DEV (main + dup + decoys), 5-fold cross-fitted
        dev_listwise_null  - stage3_assigner.ListwiseNullCalibrator: one softmax over
                             [none, candidates] with query-level features, fit on DEV, cross-fitted
     DEV metrics use out-of-fold probabilities; TEST uses a calibrator fit on all of DEV.

Usage:
  .venv/bin/python scripts/data/build_eval_splits.py     # once, writes data/eval_queries.csv
  .venv/bin/python scripts/eval/eval_protocol.py         # all three ChEBI modes
  .venv/bin/python scripts/eval/eval_protocol.py --chebi holdout
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import argparse
import csv
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch

from plain_to_recon.chem_normalizer import normalize_text
from scripts.eval.eval_stage3_e2e import compute_ece
from plain_to_recon.stage2 import CEScorer, POOL_K, TOP_K, query_slices, run_pipeline
from plain_to_recon.prefilter import ReconPrefilter
from plain_to_recon.recon_loader import load_recon3d
from plain_to_recon.stage1_hybrid import HybridStage1Retriever
from plain_to_recon.stage3_assigner import (
    CalibratedMetaScorer,
    ListwiseNullCalibrator,
    assign_hungarian_with_unmatched,
)

DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
EVAL_CSV = DATA_DIR / "eval_queries.csv"
VAL_JSONL = DATA_DIR / "ce_val.jsonl"
CHEBI_JSON = DATA_DIR / "recon3d_chebi_synonyms.json"
CE_MODEL_DIR = ROOT / "models" / "ce_listwise"

TAU_GRID = [0.01] + [round(float(x), 2) for x in np.arange(0.05, 0.951, 0.05)]
METHODS = ("greedy", "hungarian")
# Scenario -> which query kinds it contains
SCENARIOS = {
    "closed": ("main",),
    "open": ("main", "decoy"),
    "open_dup": ("main", "dup", "decoy"),
}
SELECTION_SCENARIO = "open_dup"  # tau is chosen on DEV for this, the most realistic one


def split_probs(s1, probs) -> list[list[tuple[str, float]]]:
    lists, off = [], 0
    for cands in s1:
        k = len(cands)
        lists.append([(c.base_id, float(p)) for c, p in zip(cands, probs[off : off + k])])
        off += k
    return lists


# ----------------------------------------------------------------------------- metrics
def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def category(row: dict) -> str:
    src = row["source"]
    if src.startswith("nodb_perturbed"):
        return "nodb_perturbed"
    return src.split(":")[0]


def ranking_metrics(rows, s1, cand_lists) -> dict:
    """Threshold-free metrics over in-Recon3D queries (main + dup)."""
    per: dict[str, dict] = defaultdict(lambda: {"n": 0, "r20": 0, "top1": 0, "mrr": 0.0, "exact_hit": 0})
    for row, cands, cl in zip(rows, s1, cand_lists):
        if row["kind"] == "decoy":
            continue
        tid = row["true_base_id"]
        ranked = [b for b, _ in sorted(cl, key=lambda x: -x[1])]
        rank = ranked.index(tid) + 1 if tid in ranked else None
        exact = any(c.base_id == tid and c.sparse_score >= 0.999 for c in cands)
        for key in ("ALL_in_recon", category(row)):
            s = per[key]
            s["n"] += 1
            s["exact_hit"] += int(exact)
            if rank is not None:
                s["r20"] += 1
                s["mrr"] += 1.0 / rank
                s["top1"] += int(rank == 1)
    out = {}
    for key, s in per.items():
        n = s["n"]
        lo, hi = wilson(s["top1"], n)
        out[key] = {
            "n": n,
            "stage1_recall@20": s["r20"] / n,
            "top1_acc": s["top1"] / n,
            "top1_acc_ci95": [lo, hi],
            "mrr": s["mrr"] / n,
            "exact_dictionary_hit_rate": s["exact_hit"] / n,
        }
    return out


def calibration_metrics(rows, s1, probs, cand_lists) -> dict:
    y_pair = np.array(
        [1.0 if c.base_id == r["true_base_id"] else 0.0 for r, cands in zip(rows, s1) for c in cands]
    )
    top_p, top_ok = [], []
    for r, cl in zip(rows, cand_lists):
        if not cl:
            continue
        b, p = max(cl, key=lambda x: x[1])
        top_p.append(p)
        top_ok.append(1.0 if (r["kind"] != "decoy" and b == r["true_base_id"]) else 0.0)
    tp, to = np.array(top_p), np.array(top_ok)
    return {
        "pair_ece": compute_ece(probs, y_pair),
        "top1_ece": compute_ece(tp, to),
        "top1_brier": float(np.mean((tp - to) ** 2)),
        "mean_top1_prob": float(tp.mean()),
        "top1_accuracy_incl_decoys_as_wrong": float(to.mean()),
    }


def assign(method: str, queries, cand_lists, tau: float) -> list[str | None]:
    if method == "hungarian":
        res = assign_hungarian_with_unmatched(queries, cand_lists, threshold=tau)
        return [a.assigned_base_id for a in res]
    out: list[str | None] = []
    for cl in cand_lists:
        if not cl:
            out.append(None)
            continue
        b, p = max(cl, key=lambda x: x[1])
        out.append(b if p >= tau else None)
    return out


def assignment_metrics(rows, cand_lists, method: str, tau: float, kinds: tuple[str, ...]) -> dict:
    idx = [i for i, r in enumerate(rows) if r["kind"] in kinds]
    sub_rows = [rows[i] for i in idx]
    sub_lists = [cand_lists[i] for i in idx]
    t0 = time.perf_counter()
    assigned = assign(method, [r["query"] for r in sub_rows], sub_lists, tau)
    dt_ms = (time.perf_counter() - t0) * 1000

    n_in = sum(1 for r in sub_rows if r["kind"] != "decoy")
    n_dec = len(sub_rows) - n_in
    n_assigned = sum(1 for a in assigned if a is not None)
    correct = sum(1 for r, a in zip(sub_rows, assigned) if r["kind"] != "decoy" and a == r["true_base_id"])
    rejected = sum(1 for r, a in zip(sub_rows, assigned) if r["kind"] == "decoy" and a is None)
    dup_ok = sum(1 for r, a in zip(sub_rows, assigned) if r["kind"] == "dup" and a == r["true_base_id"])
    n_dup = sum(1 for r in sub_rows if r["kind"] == "dup")

    prec = correct / n_assigned if n_assigned else 0.0
    rec = correct / n_in if n_in else 0.0
    f1 = 2 * prec * rec / (prec + rec) if prec + rec else 0.0
    return {
        "tau": tau,
        "n_in_recon": n_in,
        "n_decoys": n_dec,
        "assigned": n_assigned,
        "correct": correct,
        "precision": prec,
        "recall": rec,
        "recall_ci95": list(wilson(correct, n_in)),
        "f1": f1,
        "decoy_rejection": rejected / n_dec if n_dec else None,
        "dup_query_recall": dup_ok / n_dup if n_dup else None,
        "time_ms": dt_ms,
    }


# ----------------------------------------------------------------------------- main
def holdout_synonyms(syns: dict[str, list[str]], banned_norm: set[str]) -> tuple[dict, int]:
    out, removed = {}, 0
    for bid, names in syns.items():
        kept = [n for n in names if normalize_text(n) not in banned_norm]
        removed += len(names) - len(kept)
        if kept:
            out[bid] = kept
    return out, removed


CALIBRATORS = ("val_pointwise", "dev_pointwise", "dev_listwise_null")
N_FOLDS = 5


def dev_folds(rows: list[dict], seed: int = 7) -> list[int]:
    """Fold id per row; main/dup queries of the same metabolite share a fold."""
    rng = np.random.default_rng(seed)
    keys = sorted({r["true_base_id"] or f"decoy::{r['query']}" for r in rows})
    perm = rng.permutation(len(keys))
    fold_of = {k: int(perm[i] % N_FOLDS) for i, k in enumerate(keys)}
    return [fold_of[r["true_base_id"] or f"decoy::{r['query']}"] for r in rows]


def gather(X: np.ndarray, slices, idx: list[int]) -> tuple[np.ndarray, list[tuple[int, int]]]:
    """Sub-matrix of the pairs of queries `idx`, with re-based slices."""
    parts, new_slices, off = [], [], 0
    for i in idx:
        s, e = slices[i]
        parts.append(X[s:e])
        new_slices.append((off, off + e - s))
        off += e - s
    return (np.concatenate(parts) if parts else X[:0]), new_slices


def targets_for(rows, s1) -> list[int]:
    out = []
    for r, cands in zip(rows, s1):
        ids = [c.base_id for c in cands]
        tid = r["true_base_id"]
        out.append(ids.index(tid) if tid and tid in ids else -1)
    return out


def pair_labels(rows, s1) -> np.ndarray:
    return np.array(
        [1.0 if r["true_base_id"] and c.base_id == r["true_base_id"] else 0.0 for r, cands in zip(rows, s1) for c in cands]
    )


def fit_predict(kind: str, X_tr, sl_tr, rows_tr, s1_tr, X_ap, sl_ap) -> np.ndarray:
    if kind == "dev_pointwise":
        return CalibratedMetaScorer.fit(X_tr, pair_labels(rows_tr, s1_tr), l2=2.0).predict_proba(X_ap)
    cal = ListwiseNullCalibrator.fit(X_tr, sl_tr, targets_for(rows_tr, s1_tr), l2=2.0)
    return cal.predict(X_ap, sl_ap)[0]


def evaluate_mode(mode, retriever, scorer, mets, met_by_id, chebi, rows, val_queries) -> dict:
    t0 = time.perf_counter()
    banned = {normalize_text(r["query"]) for r in rows} | {normalize_text(q) for q, _ in val_queries}
    removed = 0
    if mode == "full":
        syns = chebi
    elif mode == "holdout":
        syns, removed = holdout_synonyms(chebi, banned)
    else:
        syns = None
    retriever.sparse = ReconPrefilter(mets, extra_synonyms=syns)
    print(f"\n######## ChEBI mode = {mode}  (synonyms removed by holdout: {removed})")

    # Stage 1 + CE features: Recon3D val queries (for the historical calibrator) and eval rows
    vq = [q for q, _ in val_queries]
    v_s1, X_val = run_pipeline(retriever, scorer, met_by_id, vq)
    y_val = np.array(
        [1.0 if c.base_id == tid else 0.0 for (_, tid), cands in zip(val_queries, v_s1) for c in cands]
    )
    s1_all, X_all = run_pipeline(retriever, scorer, met_by_id, [r["query"] for r in rows])
    sl_all = query_slices(s1_all)

    dev_idx = [i for i, r in enumerate(rows) if r["split"] == "dev"]
    test_idx = [i for i, r in enumerate(rows) if r["split"] == "test"]
    dev_rows = [rows[i] for i in dev_idx]
    dev_s1 = [s1_all[i] for i in dev_idx]
    X_dev, sl_dev = gather(X_all, sl_all, dev_idx)
    X_test, sl_test = gather(X_all, sl_all, test_idx)

    probs: dict[str, dict[str, np.ndarray]] = {}
    # 1. Historical: pointwise LR fit on Recon3D val queries (every query has a true match)
    meta = CalibratedMetaScorer.fit(X_val, y_val, l2=2.0)
    probs["val_pointwise"] = {"dev": meta.predict_proba(X_dev), "test": meta.predict_proba(X_test)}
    # 2./3. Fit on DEV (main + dup + decoys). Dev probabilities are out-of-fold (5 folds grouped by
    #       metabolite) so tau selection on dev stays honest; test uses a fit on all of dev.
    folds = dev_folds(dev_rows)
    for kind in ("dev_pointwise", "dev_listwise_null"):
        oof = np.zeros(len(X_dev))
        for f in range(N_FOLDS):
            tr = [i for i, fo in enumerate(folds) if fo != f]
            ap = [i for i, fo in enumerate(folds) if fo == f]
            X_tr, sl_tr = gather(X_dev, sl_dev, tr)
            X_ap, sl_ap = gather(X_dev, sl_dev, ap)
            p = fit_predict(kind, X_tr, sl_tr, [dev_rows[i] for i in tr], [dev_s1[i] for i in tr], X_ap, sl_ap)
            for (s, e), (ls, le) in zip([sl_dev[i] for i in ap], sl_ap):
                oof[s:e] = p[ls:le]
        p_test = fit_predict(kind, X_dev, sl_dev, dev_rows, dev_s1, X_test, sl_test)
        probs[kind] = {"dev": oof, "test": p_test}

    result = {"chebi_mode": mode, "chebi_synonyms_removed": removed, "calibrators": {}}
    for kind in CALIBRATORS:
        per_split = {}
        for split, idx, sl in (("dev", dev_idx, sl_dev), ("test", test_idx, sl_test)):
            p = probs[kind][split]
            s_rows = [rows[i] for i in idx]
            s_s1 = [s1_all[i] for i in idx]
            lists = [[(c.base_id, float(pp)) for c, pp in zip(cands, p[s:e])] for cands, (s, e) in zip(s_s1, sl)]
            per_split[split] = (s_rows, s_s1, lists, p)

        dev_rows_k, _, dev_lists, _ = per_split["dev"]
        dev_grid = {
            m: [assignment_metrics(dev_rows_k, dev_lists, m, t, SCENARIOS[SELECTION_SCENARIO]) for t in TAU_GRID]
            for m in METHODS
        }
        selected = {m: max(dev_grid[m], key=lambda d: d["f1"])["tau"] for m in METHODS}
        res_k = {"selected_tau_on_dev": selected, "dev_tau_grid": dev_grid, "splits": {}}
        for split, (s_rows, s_s1, s_lists, s_probs) in per_split.items():
            res_k["splits"][split] = {
                "ranking": ranking_metrics(s_rows, s_s1, s_lists),
                "calibration": calibration_metrics(s_rows, s_s1, s_probs, s_lists),
                "assignment": {
                    m: {sc: assignment_metrics(s_rows, s_lists, m, selected[m], kinds) for sc, kinds in SCENARIOS.items()}
                    for m in METHODS
                },
            }
        result["calibrators"][kind] = res_k

    # Calibrator choice is made on DEV (out-of-fold): lowest top-1 Brier score
    result["selected_calibrator_on_dev"] = min(
        CALIBRATORS, key=lambda k: result["calibrators"][k]["splits"]["dev"]["calibration"]["top1_brier"]
    )
    result["seconds"] = time.perf_counter() - t0
    print_mode(result)
    return result


def print_mode(res: dict) -> None:
    print(f"--- ChEBI {res['chebi_mode']}: DEV = out-of-fold, TEST = locked; selected on dev: {res['selected_calibrator_on_dev']}")
    hdr = (
        f"{'calibrator':18s} {'split':5s} {'Top-1':>6s} {'ECE@1':>6s} {'Brier@1':>7s} {'meanP@1':>7s} {'acc@1':>6s} | "
        f"{'tau':>4s} {'P':>5s} {'R':>5s} {'F1':>5s} {'decoy':>5s} (greedy open_dup)"
    )
    print(hdr)
    for kind, rk in res["calibrators"].items():
        for split in ("dev", "test"):
            sp = rk["splits"][split]
            r = sp["ranking"]["ALL_in_recon"]
            c = sp["calibration"]
            a = sp["assignment"]["greedy"]["open_dup"]
            print(
                f"{kind:18s} {split:5s} {100*r['top1_acc']:5.1f}% {c['top1_ece']:6.3f} {c['top1_brier']:7.3f} "
                f"{c['mean_top1_prob']:7.3f} {c['top1_accuracy_incl_decoys_as_wrong']:6.3f} | "
                f"{a['tau']:4.2f} {100*a['precision']:4.1f} {100*a['recall']:4.1f} {100*a['f1']:4.1f} "
                f"{100*a['decoy_rejection']:5.1f}"
            )



def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--chebi", choices=["full", "holdout", "off", "all"], default="all")
    ap.add_argument("--model-dir", default=str(CE_MODEL_DIR))
    ap.add_argument(
        "--val-file",
        default=str(VAL_JSONL),
        help="Pair file whose Recon3D val positives fit the calibrator (use the one paired with the model)",
    )
    args = ap.parse_args()

    if not EVAL_CSV.exists():
        raise SystemExit(f"{EVAL_CSV} not found: run build_eval_splits.py first")
    with EVAL_CSV.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    val_queries: list[tuple[str, str]] = []
    seen: set[str] = set()
    with Path(args.val_file).open("r", encoding="utf-8") as f:
        for line in f:
            d = json.loads(line)
            if d["label"] == 1 and d["source"] != "kegg_external_sem" and d["query"] not in seen:
                seen.add(d["query"])
                val_queries.append((d["query"], d["base_id"]))

    device = "cuda" if torch.cuda.is_available() else "cpu"
    mets = load_recon3d(DATA_DIR / "Recon3D.json")
    met_by_id = {m.base_id: m for m in mets}
    chebi = json.loads(CHEBI_JSON.read_text(encoding="utf-8"))
    # synonyms_path=None: the sparse index is rebuilt per ChEBI mode inside evaluate_mode
    retriever = HybridStage1Retriever(metabolites=mets, synonyms_path=None, device=device)
    scorer = CEScorer(Path(args.model_dir), device)

    modes = ["full", "holdout", "off"] if args.chebi == "all" else [args.chebi]
    results = {
        "created": time.strftime("%Y-%m-%d %H:%M:%S"),
        "model_dir": args.model_dir,
        "val_file": args.val_file,
        "eval_csv": str(EVAL_CSV.name),
        "n_rows": {
            f"{s}/{k}": sum(1 for r in rows if r["split"] == s and r["kind"] == k)
            for s in ("dev", "test")
            for k in ("main", "dup", "decoy")
        },
        "n_val_calibration_queries": len(val_queries),
        "selection_rule": f"tau maximizing F1 on DEV scenario '{SELECTION_SCENARIO}', per method",
        "modes": {},
    }
    for mode in modes:
        results["modes"][mode] = evaluate_mode(mode, retriever, scorer, mets, met_by_id, chebi, rows, val_queries)

    RESULTS_DIR.mkdir(exist_ok=True)
    out = RESULTS_DIR / f"eval_protocol_{time.strftime('%Y%m%d_%H%M%S')}.json"
    out.write_text(json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved full results -> {out}")


if __name__ == "__main__":
    main()
