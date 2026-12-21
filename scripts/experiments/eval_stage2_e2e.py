"""End-to-end Stage 1 (Hybrid 2:1) -> Stage 2 (Cross-Encoder) evaluation & ONNX INT8 CPU benchmark."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import argparse
import csv
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import onnxruntime as ort
import torch
from transformers import AutoModelForSequenceClassification, AutoTokenizer

from plain_to_recon.stage1_hybrid import HybridStage1Retriever

DATA_DIR = ROOT / "data"
MODELS_DIR = ROOT / "models"
TEST_CSV = DATA_DIR / "test_1000.csv"


def export_onnx_int8(model_dir: Path, onnx_fp32: Path, onnx_int8: Path, max_length: int = 96) -> None:
    """Export PyTorch Cross-Encoder to ONNX FP32 and dynamically quantize to INT8 for CPU."""
    from onnxruntime.quantization import QuantType, quantize_dynamic

    tokenizer = AutoTokenizer.from_pretrained(model_dir)
    model = AutoModelForSequenceClassification.from_pretrained(
        model_dir, use_kernels=False
    ).cpu().eval()

    dummy = tokenizer(
        ["D-glucose 6-phosphate"],
        ["D-Glucose 6-phosphate"],
        padding="max_length",
        truncation=True,
        max_length=max_length,
        return_tensors="pt",
    )
    input_names = ["input_ids", "attention_mask"]
    dynamic_axes = {
        "input_ids": {0: "batch", 1: "seq"},
        "attention_mask": {0: "batch", 1: "seq"},
        "logits": {0: "batch"},
    }
    args = (dummy["input_ids"], dummy["attention_mask"])

    onnx_fp32.parent.mkdir(parents=True, exist_ok=True)
    torch.onnx.export(
        model,
        args,
        str(onnx_fp32),
        input_names=input_names,
        output_names=["logits"],
        dynamic_axes=dynamic_axes,
        opset_version=17,
    )
    quantize_dynamic(
        model_input=str(onnx_fp32),
        model_output=str(onnx_int8),
        weight_type=QuantType.QInt8,
    )
    mb_fp32 = onnx_fp32.stat().st_size / (1024 * 1024)
    mb_int8 = onnx_int8.stat().st_size / (1024 * 1024)
    print(f"Exported ONNX: FP32={mb_fp32:.1f} MB -> INT8={mb_int8:.1f} MB ({onnx_int8})")


def score_pairs_torch(
    model_dir: Path,
    pairs: list[tuple[str, str]],
    batch_size: int = 256,
    max_length: int = 96,
    device: str = "cuda",
) -> np.ndarray:
    tokenizer = AutoTokenizer.from_pretrained(model_dir)
    model = AutoModelForSequenceClassification.from_pretrained(
        model_dir, use_kernels=False
    ).to(device).eval()
    use_bf16 = device == "cuda" and torch.cuda.is_bf16_supported()

    scores: list[np.ndarray] = []
    with torch.inference_mode():
        for i in range(0, len(pairs), batch_size):
            chunk = pairs[i : i + batch_size]
            enc = tokenizer(
                [p[0] for p in chunk],
                [p[1] for p in chunk],
                padding=True,
                truncation=True,
                max_length=max_length,
                return_tensors="pt",
            ).to(device)
            with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=use_bf16):
                logits = model(**enc).logits.squeeze(-1)
            scores.append(logits.float().cpu().numpy())
    return np.concatenate(scores)


def score_pairs_onnx_cpu(
    model_dir: Path,
    onnx_path: Path,
    pairs: list[tuple[str, str]],
    batch_size: int = 64,
    max_length: int = 96,
) -> np.ndarray:
    tokenizer = AutoTokenizer.from_pretrained(model_dir)
    sess = ort.InferenceSession(str(onnx_path), providers=["CPUExecutionProvider"])
    scores: list[np.ndarray] = []

    for i in range(0, len(pairs), batch_size):
        chunk = pairs[i : i + batch_size]
        enc = tokenizer(
            [p[0] for p in chunk],
            [p[1] for p in chunk],
            padding=True,
            truncation=True,
            max_length=max_length,
            return_tensors="np",
        )
        logits = sess.run(
            ["logits"],
            {
                "input_ids": enc["input_ids"].astype(np.int64),
                "attention_mask": enc["attention_mask"].astype(np.int64),
            },
        )[0].squeeze(-1)
        scores.append(logits.astype(np.float32))
    return np.concatenate(scores)


def evaluate_e2e(
    rows: list[dict[str, str]],
    stage1_cands: list[list],
    pair_logits: np.ndarray,
    top_k: int,
    title: str = "Pure Cross-Encoder",
    fuse_stage1: bool = False,
) -> None:
    stats = defaultdict(lambda: {"n": 0, "r1": 0, "r3": 0, "r5": 0, "mrr": 0.0})
    offset = 0
    for row, cands in zip(rows, stage1_cands):
        k = len(cands)
        logits = pair_logits[offset : offset + k]
        offset += k

        if fuse_stage1:
            # Sigmoid CE probability + Stage 1 dense/sparse/marker signals
            probs = 1.0 / (1.0 + np.exp(-np.clip(logits, -30.0, 30.0)))
            s1_bonus = np.array(
                [0.40 * c.dense_score + 0.25 * c.sparse_score + 0.12 * c.marker_adj for c in cands],
                dtype=np.float32,
            )
            score_vec = probs + s1_bonus
        else:
            score_vec = logits

        order = np.argsort(-score_vec)
        ranked_ids = [cands[int(i)].base_id for i in order]
        true_id = row["true_base_id"]
        cat = "nodb_perturbed" if row["source"].startswith("nodb_perturbed") else row["source"]
        rank = ranked_ids.index(true_id) + 1 if true_id in ranked_ids else None

        for key in ("ALL", cat):
            s = stats[key]
            s["n"] += 1
            if rank is not None:
                s["mrr"] += 1.0 / rank
                if rank <= 1:
                    s["r1"] += 1
                if rank <= 3:
                    s["r3"] += 1
                if rank <= 5:
                    s["r5"] += 1

    print(f"\n=== End-to-End Stage 1 (K={top_k}) -> {title} ===")
    print(f"{'Category':18s} | {'N':>4s} | {'R@1':>6s} | {'R@3':>6s} | {'R@5':>6s} | {'MRR':>6s}")
    print("-" * 60)
    for key in ("ALL", "kegg_real_same", "kegg_real_diff", "nodb_perturbed"):
        if key not in stats:
            continue
        s = stats[key]
        n = s["n"]
        print(
            f"{key:18s} | {n:4d} | "
            f"{100*s['r1']/n:5.1f}% | "
            f"{100*s['r3']/n:5.1f}% | "
            f"{100*s['r5']/n:5.1f}% | "
            f"{s['mrr']/n:6.3f}"
        )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model-dir", type=str, default=str(MODELS_DIR / "ce_best"))
    parser.add_argument("--top-k", type=int, default=15)
    parser.add_argument("--onnx-cpu", action="store_true", help="Export INT8 ONNX & benchmark on CPU")
    args = parser.parse_args()

    model_dir = Path(args.model_dir)
    with TEST_CSV.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    queries = [r["query"] for r in rows]

    retriever = HybridStage1Retriever()
    stage1_cands = retriever.retrieve_batch(queries, top_k=args.top_k, pool_k=40)

    pairs = [
        (r["query"], c.clean_name or c.recon_name)
        for r, cands in zip(rows, stage1_cands)
        for c in cands
    ]
    print(f"Scoring {len(pairs)} (query, candidate) pairs...")

    if args.onnx_cpu:
        onnx_fp32 = model_dir / "model_fp32.onnx"
        onnx_int8 = model_dir / "model_int8.onnx"
        if not onnx_int8.exists():
            export_onnx_int8(model_dir, onnx_fp32, onnx_int8)
        t0 = time.perf_counter()
        probs = score_pairs_onnx_cpu(model_dir, onnx_int8, pairs)
        dt = time.perf_counter() - t0
        print(f"ONNX INT8 CPU: {len(pairs)} pairs in {dt:.2f}s ({len(pairs)/dt:.1f} pairs/s)")
    else:
        device = "cuda" if torch.cuda.is_available() else "cpu"
        t0 = time.perf_counter()
        probs = score_pairs_torch(model_dir, pairs, device=device)
        dt = time.perf_counter() - t0
        print(f"PyTorch ({device}): {len(pairs)} pairs in {dt:.2f}s ({len(pairs)/dt:.1f} pairs/s)")

    evaluate_e2e(rows, stage1_cands, probs, top_k=args.top_k, title="Pure Cross-Encoder", fuse_stage1=False)
    evaluate_e2e(rows, stage1_cands, probs, top_k=args.top_k, title="Cross-Encoder + Stage 1 Fusion", fuse_stage1=True)


if __name__ == "__main__":
    main()
