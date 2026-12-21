"""End-to-end Stage 1 -> Stage 2 (Calibrated Meta-Scorer) -> Stage 3 (Thresholded Hungarian).

Tests:
  1. Learned Meta-Scorer calibration (fit strictly on Recon3D val set, evaluated on test_1000.csv).
  2. Greedy Top-1 vs Thresholded Hungarian on test_1000.csv (1,000 in-Recon3D metabolites).
  3. Open-World Stress Test: 1,000 in-Recon3D + 200 out-of-Recon3D KEGG compounds
     to verify No-Match rejection and collision resolution.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import csv
import json
import random
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch

from scripts.data.build_test_dataset import load_kegg_names
from scripts.experiments.eval_stage2_e2e import score_pairs_torch
from plain_to_recon.recon_loader import format_candidate_text, load_recon3d
from plain_to_recon.stage1_hybrid import HybridStage1Retriever, Stage1Candidate
from plain_to_recon.stage2 import build_feature_matrix, ce_candidate_text as _ce_cand_text
from plain_to_recon.stage3_assigner import CalibratedMetaScorer, assign_hungarian_with_unmatched

DATA_DIR = ROOT / "data"
MODELS_DIR = ROOT / "models"
RECON_PATH = DATA_DIR / "Recon3D.json"
KEGG_PATH = DATA_DIR / "kegg_compounds.tsv"
VAL_JSONL = DATA_DIR / "ce_val.jsonl"
TEST_CSV = DATA_DIR / "test_1000.csv"
CE_MODEL_DIR = MODELS_DIR / "ce_listwise"


def compute_ece(probs: np.ndarray, labels: np.ndarray, n_bins: int = 10) -> float:
    bins = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    n = len(probs)
    for i in range(n_bins):
        lo, hi = bins[i], bins[i + 1]
        mask = (probs >= lo) & (probs <= hi if i == n_bins - 1 else probs < hi)
        if np.any(mask):
            ece += (np.sum(mask) / n) * abs(float(np.mean(probs[mask]) - np.mean(labels[mask])))
    return ece


def main() -> None:
    device = "cuda" if torch.cuda.is_available() else "cpu"
    mets = load_recon3d(RECON_PATH)
    met_by_id = {m.base_id: m for m in mets}
    retriever = HybridStage1Retriever(metabolites=mets, device=device)

    # 1. Fit CalibratedMetaScorer strictly on Recon3D validation queries (not test_1000!)
    val_queries: list[tuple[str, str]] = []  # (query, true_base_id)
    seen_vq: set[str] = set()
    with VAL_JSONL.open("r", encoding="utf-8") as f:
        for line in f:
            d = json.loads(line)
            if d["label"] == 1 and d["source"] != "kegg_external_sem":
                if d["query"] not in seen_vq:
                    seen_vq.add(d["query"])
                    val_queries.append((d["query"], d["base_id"]))

    print(f"1) Fitting CalibratedMetaScorer on {len(val_queries)} unseen Recon3D val queries...")
    vq_texts = [q for q, _ in val_queries]
    val_s1 = retriever.retrieve_batch(vq_texts, top_k=20, pool_k=40)
    val_pairs = [
        (q, _ce_cand_text(met_by_id, c))
        for q, cands in zip(vq_texts, val_s1)
        for c in cands
    ]
    val_logits = score_pairs_torch(CE_MODEL_DIR, val_pairs, device=device)
    X_val = build_feature_matrix(val_s1, val_logits)
    y_val = np.array(
        [
            1.0 if c.base_id == true_id else 0.0
            for (_, true_id), cands in zip(val_queries, val_s1)
            for c in cands
        ],
        dtype=np.float64,
    )

    meta = CalibratedMetaScorer.fit(X_val, y_val, l2=2.0)
    feat_names = [
        "ce_logit", "ce_prob", "dense", "sparse", "marker", "ce_margin", "dense_margin", "exact_syn"
    ]
    print("   Learned Meta-Scorer weights (standardized):")
    for fn, w in zip(feat_names, meta.weights):
        print(f"     {fn:14s}: {w:+.3f}")
    print(f"     {'bias':14s}: {meta.bias:+.3f}\n")

    # 2. Score untouched test_1000.csv
    with TEST_CSV.open("r", encoding="utf-8") as f:
        test_rows = list(csv.DictReader(f))
    test_queries = [r["query"] for r in test_rows]
    test_true_ids = [r["true_base_id"] for r in test_rows]

    print("2) Running Stage 1 (K=20) + Stage 2 (Calibrated Meta-Scorer) on test_1000.csv...")
    test_s1 = retriever.retrieve_batch(test_queries, top_k=20, pool_k=40)
    s1_r20 = sum(
        1 for tid, cands in zip(test_true_ids, test_s1) if any(c.base_id == tid for c in cands)
    )
    print(f"   Stage 1 (with ChEBI synonyms) R@20 on test_1000: {s1_r20}/1000 ({100*s1_r20/1000:.1f}%)")
    test_pairs = [
        (q, _ce_cand_text(met_by_id, c))
        for q, cands in zip(test_queries, test_s1)
        for c in cands
    ]
    test_logits = score_pairs_torch(CE_MODEL_DIR, test_pairs, device=device)
    X_test = build_feature_matrix(test_s1, test_logits)
    test_probs = meta.predict_proba(X_test)
    y_test = np.array(
        [
            1.0 if c.base_id == true_id else 0.0
            for true_id, cands in zip(test_true_ids, test_s1)
            for c in cands
        ],
        dtype=np.float64,
    )

    # Calibration diagnostics
    ece = compute_ece(test_probs, y_test)
    brier = float(np.mean((test_probs - y_test) ** 2))
    print(f"   Calibration on test_1000 (20,000 pairs): ECE = {ece:.4f}, Brier = {brier:.4f}")

    # Convert to per-query candidate lists [(base_id, prob), ...]
    test_cand_lists: list[list[tuple[str, float]]] = []
    offset = 0
    for cands in test_s1:
        k = len(cands)
        ps = test_probs[offset : offset + k]
        offset += k
        test_cand_lists.append([(c.base_id, float(p)) for c, p in zip(cands, ps)])

    # Greedy Top-1 (no threshold)
    greedy_correct = sum(
        1 for true_id, cl in zip(test_true_ids, test_cand_lists)
        if cl and max(cl, key=lambda x: x[1])[0] == true_id
    )
    print(f"\n=== Closed-World Benchmark (test_1000.csv, N=1000 unique Recon3D metabolites) ===")
    print(f"Greedy Top-1 (no threshold): Correct = {greedy_correct}/1000 ({100*greedy_correct/1000:.1f}%)")

    print(f"\n{'Method / Threshold':26s} | {'Assigned':>8s} | {'Correct':>7s} | {'Precision':>9s} | {'Recall':>7s} | {'Reassigned':>10s} | {'Time':>7s}")
    print("-" * 92)
    for tau in (0.01, 0.15, 0.25, 0.35, 0.50):
        t0 = time.perf_counter()
        assigns = assign_hungarian_with_unmatched(test_queries, test_cand_lists, threshold=tau)
        dt_ms = (time.perf_counter() - t0) * 1000

        n_assigned = sum(1 for a in assigns if a.assigned_base_id is not None)
        n_correct = sum(1 for a, tid in zip(assigns, test_true_ids) if a.assigned_base_id == tid)
        n_reassigned = sum(1 for a in assigns if a.was_reassigned_by_hungarian)
        prec = 100 * n_correct / max(n_assigned, 1)
        rec = 100 * n_correct / len(test_true_ids)
        print(
            f"Hungarian (tau={tau:.2f})      | {n_assigned:8d} | {n_correct:7d} | "
            f"{prec:8.1f}% | {rec:6.1f}% | {n_reassigned:10d} | {dt_ms:5.1f}ms"
        )

    # Show concrete collision fixes by Hungarian at tau=0.01
    assigns_01 = assign_hungarian_with_unmatched(test_queries, test_cand_lists, threshold=0.01)
    fixed = [
        (a, test_true_ids[a.query_idx])
        for a in assigns_01
        if a.was_reassigned_by_hungarian
        and a.assigned_base_id == test_true_ids[a.query_idx]
        and a.greedy_base_id != test_true_ids[a.query_idx]
    ]
    broken = [
        (a, test_true_ids[a.query_idx])
        for a in assigns_01
        if a.was_reassigned_by_hungarian
        and a.assigned_base_id != test_true_ids[a.query_idx]
        and a.greedy_base_id == test_true_ids[a.query_idx]
    ]
    print(f"\nHungarian collision impact (tau=0.01): Fixed {len(fixed)} wrong greedy hits, broke {len(broken)} correct hits (net {len(fixed)-len(broken):+d}).")
    for a, tid in fixed[:5]:
        print(
            f"  [FIXED] Q={a.query!r}: greedy={a.greedy_base_id}({a.greedy_probability:.2f}) "
            f"-> hungarian={a.assigned_base_id}({a.probability:.2f}) [TRUE={tid}]"
        )

    # 3. Open-World Stress Test: 1,000 in-Recon3D + 200 out-of-Recon3D KEGG compounds
    kegg = load_kegg_names(KEGG_PATH)
    recon_kegg_ids = {
        kid for m in mets for kid in m.annotations.get("kegg.compound", [])
    }
    recon_names_lower = {m.clean_name.lower() for m in mets} | {m.name.lower() for m in mets}
    non_recon_pool = [
        names[0]
        for cid, names in kegg.items()
        if cid not in recon_kegg_ids
        and len(names[0]) >= 5
        and names[0].lower() not in recon_names_lower
    ]
    rng = random.Random(99)
    rng.shuffle(non_recon_pool)
    decoys = non_recon_pool[:200]

    decoy_s1 = retriever.retrieve_batch(decoys, top_k=20, pool_k=40)
    decoy_pairs = [
        (q, _ce_cand_text(met_by_id, c))
        for q, cands in zip(decoys, decoy_s1)
        for c in cands
    ]
    decoy_logits = score_pairs_torch(CE_MODEL_DIR, decoy_pairs, device=device)
    X_decoy = build_feature_matrix(decoy_s1, decoy_logits)
    decoy_probs = meta.predict_proba(X_decoy)

    decoy_cand_lists: list[list[tuple[str, float]]] = []
    offset = 0
    for cands in decoy_s1:
        k = len(cands)
        ps = decoy_probs[offset : offset + k]
        offset += k
        decoy_cand_lists.append([(c.base_id, float(p)) for c, p in zip(cands, ps)])

    mixed_queries = test_queries + decoys
    mixed_cands = test_cand_lists + decoy_cand_lists
    mixed_truth: list[str | None] = list(test_true_ids) + [None] * len(decoys)

    print(f"\n=== Open-World Stress Test (1,000 In-Recon3D + 200 Out-of-Recon3D Decoys) ===")
    print(f"{'Threshold':12s} | {'In-Recon Rec':>12s} | {'In-Recon Prec':>13s} | {'Out-of-Recon Rejected':>21s} | {'Overall Acc':>11s}")
    print("-" * 82)
    for tau in (0.15, 0.25, 0.35, 0.50, 0.65):
        assigns = assign_hungarian_with_unmatched(mixed_queries, mixed_cands, threshold=tau)
        in_correct = sum(1 for a, t in zip(assigns[:1000], mixed_truth[:1000]) if a.assigned_base_id == t)
        in_assigned = sum(1 for a in assigns if a.assigned_base_id is not None)
        out_rejected = sum(1 for a in assigns[1000:] if a.assigned_base_id is None)
        overall_ok = in_correct + out_rejected
        print(
            f"tau = {tau:.2f}   | {100*in_correct/1000:11.1f}% | {100*in_correct/max(in_assigned,1):12.1f}% | "
            f"{out_rejected:3d}/200 ({100*out_rejected/200:5.1f}%)      | {100*overall_ok/1200:10.1f}%"
        )


if __name__ == "__main__":
    main()
