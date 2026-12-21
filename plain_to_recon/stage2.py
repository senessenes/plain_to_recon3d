"""Stage 2: Cross-Encoder scoring and calibrator features.

Single source of truth shared by evaluation (eval_protocol.py, eval_stage3_e2e.py),
calibrator fitting (fit_calibrator.py) and inference (reconcile.py). A saved calibrator is only
valid for exactly these features, so they must not be re-implemented elsewhere.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import torch
from transformers import AutoModelForSequenceClassification, AutoTokenizer

from plain_to_recon.recon_loader import format_candidate_text
from plain_to_recon.stage1_hybrid import Stage1Candidate

FEATURE_VERSION = 1
FEATURE_NAMES = (
    "ce_logit",
    "ce_prob",
    "dense",
    "sparse",
    "marker",
    "ce_margin",
    "dense_margin",
    "exact_syn",
)
TOP_K = 20
POOL_K = 40


def ce_candidate_text(met_by_id: dict, c: Stage1Candidate) -> str:
    """Candidate text shown to the Cross-Encoder: name (+ informative BiGG ID) | matched variant."""
    base_txt = format_candidate_text(met_by_id[c.base_id])
    if c.matched_variant and c.sparse_score >= 0.70 and c.matched_variant not in base_txt.lower():
        return f"{base_txt} | {c.matched_variant}"
    return base_txt


def build_feature_matrix(
    stage1_lists: list[list[Stage1Candidate]],
    ce_logits: np.ndarray,
) -> np.ndarray:
    """Build [N_pairs, 8] feature matrix (see FEATURE_NAMES) in Stage 1 candidate order."""
    rows: list[list[float]] = []
    offset = 0
    for cands in stage1_lists:
        k = len(cands)
        lg = ce_logits[offset : offset + k]
        offset += k
        if k == 0:
            continue
        max_lg = float(np.max(lg))
        max_d = max(c.dense_score for c in cands)
        for c, l_val in zip(cands, lg):
            p_ce = float(1.0 / (1.0 + np.exp(-np.clip(l_val, -30.0, 30.0))))
            rows.append(
                [
                    float(l_val),
                    p_ce,
                    float(c.dense_score),
                    float(c.sparse_score),
                    float(c.marker_adj),
                    float(l_val - max_lg),
                    float(c.dense_score - max_d),
                    1.0 if c.sparse_score >= 0.999 else 0.0,
                ]
            )
    return np.array(rows, dtype=np.float64).reshape(-1, len(FEATURE_NAMES))


class CEScorer:
    """Cross-Encoder loaded once; returns raw logits for (query, candidate text) pairs."""

    def __init__(self, model_dir: str | Path, device: str | None = None, max_length: int = 96) -> None:
        self.device = device or ("cuda" if torch.cuda.is_available() else "cpu")
        self.max_length = max_length
        self.tokenizer = AutoTokenizer.from_pretrained(model_dir)
        self.model = AutoModelForSequenceClassification.from_pretrained(model_dir).to(self.device).eval()
        self.use_bf16 = self.device == "cuda" and torch.cuda.is_bf16_supported()

    @torch.inference_mode()
    def __call__(self, pairs: list[tuple[str, str]], batch_size: int = 256) -> np.ndarray:
        out: list[np.ndarray] = []
        for i in range(0, len(pairs), batch_size):
            chunk = pairs[i : i + batch_size]
            enc = self.tokenizer(
                [p[0] for p in chunk],
                [p[1] for p in chunk],
                padding=True,
                truncation=True,
                max_length=self.max_length,
                return_tensors="pt",
            ).to(self.device)
            with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=self.use_bf16):
                logits = self.model(**enc).logits.squeeze(-1)
            out.append(logits.float().cpu().numpy().reshape(-1))
        return np.concatenate(out) if out else np.zeros(0, dtype=np.float32)


def run_pipeline(retriever, scorer: CEScorer, met_by_id: dict, queries: list[str]):
    """Stage 1 + Stage 2 for a list of queries -> (stage1 candidate lists, feature matrix)."""
    s1 = retriever.retrieve_batch(queries, top_k=TOP_K, pool_k=POOL_K)
    pairs = [(q, ce_candidate_text(met_by_id, c)) for q, cands in zip(queries, s1) for c in cands]
    logits = scorer(pairs) if pairs else np.zeros(0, dtype=np.float32)
    return s1, build_feature_matrix(s1, logits)


def query_slices(s1: list[list]) -> list[tuple[int, int]]:
    """(start, end) row range of each query's candidates in the feature matrix."""
    off = np.cumsum([0] + [len(c) for c in s1])
    return [(int(off[i]), int(off[i + 1])) for i in range(len(s1))]
