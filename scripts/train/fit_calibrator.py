"""Fit, select and save the production calibrator (ListwiseNullCalibrator) for reconcile.py.

  * Fit data: the DEV split of data/eval_queries.csv (main + dup + decoy queries). The TEST split
    is never used for fitting or selection; it is only scored at the end, through the actual
    inference path (reconcile.Reconciler), as a check.
  * ChEBI regimes: in production the ChEBI layer is on, but only part of the incoming names are
    in the dictionary. The calibrator is therefore fit on DEV features computed in both the
    'full' and the 'holdout' regime (see eval_protocol.py), so it sees both situations.
  * tau: chosen per method on out-of-fold (5-fold, grouped by metabolite) DEV probabilities,
    maximizing the mean F1 over the regimes in the open_dup scenario.

Usage:
  .venv/bin/python scripts/train/fit_calibrator.py
  .venv/bin/python scripts/train/fit_calibrator.py --model-dir models/ce_listwise --out models/calibrator_ce_listwise.json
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
import time
from pathlib import Path

import numpy as np
import torch

from plain_to_recon.chem_normalizer import normalize_text
from scripts.eval.eval_protocol import (
    METHODS,
    N_FOLDS,
    SCENARIOS,
    SELECTION_SCENARIO,
    TAU_GRID,
    assignment_metrics,
    dev_folds,
    gather,
    holdout_synonyms,
    targets_for,
)
from scripts.eval.eval_stage3_e2e import compute_ece
from plain_to_recon.prefilter import ReconPrefilter
from plain_to_recon.recon_loader import load_recon3d
from plain_to_recon.stage1_hybrid import DEFAULT_SYNONYMS, HybridStage1Retriever
from plain_to_recon.stage2 import FEATURE_NAMES, FEATURE_VERSION, POOL_K, TOP_K, CEScorer, query_slices, run_pipeline
from plain_to_recon.stage3_assigner import ListwiseNullCalibrator

DATA_DIR = ROOT / "data"
EVAL_CSV = DATA_DIR / "eval_queries.csv"
CHEBI_JSON = DATA_DIR / "recon3d_chebi_synonyms.json"


def to_lists(s1, probs, slices) -> list[list[tuple[str, float]]]:
    return [[(c.base_id, float(p)) for c, p in zip(cands, probs[s:e])] for cands, (s, e) in zip(s1, slices)]


def top1_report(rows, lists) -> dict:
    """Top-1 accuracy over in-Recon3D rows and top-1 calibration over all rows (decoys = wrong)."""
    top_p, ok, in_ok, n_in = [], [], 0, 0
    for r, cl in zip(rows, lists):
        best = max(cl, key=lambda x: x[1]) if cl else (None, 0.0)
        correct = bool(r["true_base_id"]) and best[0] == r["true_base_id"]
        top_p.append(best[1])
        ok.append(1.0 if correct else 0.0)
        if r["kind"] != "decoy":
            n_in += 1
            in_ok += int(correct)
    tp, to = np.array(top_p), np.array(ok)
    return {
        "top1_acc_in_recon": in_ok / max(n_in, 1),
        "top1_ece": compute_ece(tp, to),
        "top1_brier": float(np.mean((tp - to) ** 2)),
    }


def test_check(calibrator: Path, tau: dict, test: list[dict], device: str, query_rules: bool = True) -> None:
    """Locked TEST split through the real inference path (reconcile.Reconciler); nothing is fit here."""
    from reconcile import Reconciler

    print(f"\nTEST check through reconcile.Reconciler (locked split, query rules {'on' if query_rules else 'off'}):")
    for use_chebi in (True, False):
        rec = Reconciler(calibrator, recon="bigg", use_chebi=use_chebi, device=device, query_rules=query_rules,
                         synonyms_path=DEFAULT_SYNONYMS)  # the saved calibrator was fitted with dictionary v1
        lists, _ = rec.score([r["query"] for r in test])
        rep = top1_report(test, lists)
        for method in METHODS:
            g = assignment_metrics(test, lists, method, tau[method], SCENARIOS["open_dup"])
            print(
                f"  ChEBI {'on ' if use_chebi else 'off'} {method:9s}: top-1 {100*rep['top1_acc_in_recon']:.1f}%  "
                f"ECE@1 {rep['top1_ece']:.3f}  Brier@1 {rep['top1_brier']:.3f}  open_dup P/R/F1 "
                f"{100*g['precision']:.1f}/{100*g['recall']:.1f}/{100*g['f1']:.1f}  decoy rej {100*g['decoy_rejection']:.1f}%  "
                f"dup rec {100*g['dup_query_recall']:.1f}%"
            )
        del rec


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model-dir", default="models/ce_listwise_v2")
    ap.add_argument("--out", default="models/calibrator_ce_listwise_v2.json")
    ap.add_argument("--chebi-modes", default="full,holdout")
    ap.add_argument("--l2", type=float, default=2.0)
    ap.add_argument("--skip-test-check", action="store_true")
    ap.add_argument("--test-check-only", action="store_true", help="Only run the TEST check of the saved --out calibrator")
    ap.add_argument("--no-query-rules", action="store_true", help="TEST check without reconcile's query rules")
    args = ap.parse_args()
    t0 = time.perf_counter()
    modes = [m.strip() for m in args.chebi_modes.split(",") if m.strip()]

    with EVAL_CSV.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    dev = [r for r in rows if r["split"] == "dev"]
    test = [r for r in rows if r["split"] == "test"]

    device = "cuda" if torch.cuda.is_available() else "cpu"
    if args.test_check_only:
        _, meta = ListwiseNullCalibrator.load(ROOT / args.out)
        test_check(ROOT / args.out, meta["tau"], test, device, query_rules=not args.no_query_rules)
        return
    mets = load_recon3d(DATA_DIR / "Recon3D.json")
    met_by_id = {m.base_id: m for m in mets}
    chebi = json.loads(CHEBI_JSON.read_text(encoding="utf-8"))
    banned = {normalize_text(r["query"]) for r in rows}
    retriever = HybridStage1Retriever(metabolites=mets, synonyms_path=None, device=device)
    scorer = CEScorer(ROOT / args.model_dir, device=device)

    # DEV features per ChEBI regime
    per_mode: dict[str, tuple] = {}
    for mode in modes:
        syns = chebi if mode == "full" else holdout_synonyms(chebi, banned)[0] if mode == "holdout" else None
        retriever.sparse = ReconPrefilter(mets, extra_synonyms=syns)
        s1, X = run_pipeline(retriever, scorer, met_by_id, [r["query"] for r in dev])
        per_mode[mode] = (s1, X, query_slices(s1))
        print(f"DEV features ({mode}): {len(dev)} queries, {len(X)} pairs")

    # Combined training data: the same DEV queries under each regime. Folds group by metabolite,
    # so a query never has one regime in training and the other in the held-out fold.
    folds = dev_folds(dev)
    X_all = np.concatenate([per_mode[m][1] for m in modes])
    s1_all = [c for m in modes for c in per_mode[m][0]]
    rows_all = [r for _ in modes for r in dev]
    folds_all = [f for _ in modes for f in folds]
    sl_all = query_slices(s1_all)

    oof = np.zeros(len(X_all))
    for f in range(N_FOLDS):
        tr = [i for i, fo in enumerate(folds_all) if fo != f]
        ap_ = [i for i, fo in enumerate(folds_all) if fo == f]
        X_tr, sl_tr = gather(X_all, sl_all, tr)
        X_ap, sl_ap = gather(X_all, sl_all, ap_)
        cal = ListwiseNullCalibrator.fit(X_tr, sl_tr, targets_for([rows_all[i] for i in tr], [s1_all[i] for i in tr]), l2=args.l2)
        p = cal.predict(X_ap, sl_ap)[0]
        for i, (ls, le) in zip(ap_, sl_ap):
            s, e = sl_all[i]
            oof[s:e] = p[ls:le]

    # tau per method on OOF DEV: mean F1 over regimes (each regime assigned separately)
    n_dev = len(dev)
    oof_lists = to_lists(s1_all, oof, sl_all)
    mode_lists = {m: oof_lists[k * n_dev : (k + 1) * n_dev] for k, m in enumerate(modes)}
    tau, dev_report = {}, {}
    for method in METHODS:
        scores = []
        for t in TAU_GRID:
            f1s = [assignment_metrics(dev, mode_lists[m], method, t, SCENARIOS[SELECTION_SCENARIO])["f1"] for m in modes]
            scores.append((float(np.mean(f1s)), t))
        tau[method] = max(scores)[1]
    for m in modes:
        dev_report[m] = {
            **top1_report(dev, mode_lists[m]),
            "greedy_open_dup": assignment_metrics(dev, mode_lists[m], "greedy", tau["greedy"], SCENARIOS["open_dup"]),
        }

    final = ListwiseNullCalibrator.fit(X_all, sl_all, targets_for(rows_all, s1_all), l2=args.l2)
    metadata = {
        "created": time.strftime("%Y-%m-%d %H:%M:%S"),
        "model_dir": args.model_dir,
        "feature_version": FEATURE_VERSION,
        "feature_names": list(FEATURE_NAMES),
        "query_feature_names": ["max_ce_logit", "ce_top1_minus_top2", "max_dense", "max_sparse", "any_exact"],
        "top_k": TOP_K,
        "pool_k": POOL_K,
        "fit_data": f"{EVAL_CSV.name} split=dev ({n_dev} queries) x ChEBI regimes {modes}",
        "l2": args.l2,
        "tau": tau,
        "tau_selection": f"max mean F1 over regimes, scenario {SELECTION_SCENARIO}, out-of-fold DEV ({N_FOLDS} folds)",
        "dev_out_of_fold": dev_report,
    }
    out = ROOT / args.out
    final.save(out, metadata)
    print(f"\nSaved calibrator -> {out}")
    print(f"Selected tau on DEV: {tau}")
    for m, d in dev_report.items():
        g = d["greedy_open_dup"]
        print(
            f"  DEV OOF ({m:7s}): top-1 {100*d['top1_acc_in_recon']:.1f}%  ECE@1 {d['top1_ece']:.3f}  "
            f"Brier@1 {d['top1_brier']:.3f}  greedy open_dup P/R/F1 {100*g['precision']:.1f}/{100*g['recall']:.1f}/{100*g['f1']:.1f}"
        )

    if args.skip_test_check:
        return
    del scorer, retriever
    test_check(out, tau, test, device, query_rules=not args.no_query_rules)
    print(f"Done in {time.perf_counter() - t0:.0f}s")


if __name__ == "__main__":
    main()
