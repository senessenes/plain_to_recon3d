"""Train Stage 2 Cross-Encoder for Recon3D metabolite reconciliation.

Usage (do not run until ready):
  .venv/bin/python scripts/train/train_cross_encoder.py --model models/sapbert --epochs 4 --batch-size 64
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import argparse
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch
from torch.utils.data import DataLoader, Dataset
from transformers import AutoModelForSequenceClassification, AutoTokenizer, get_cosine_schedule_with_warmup

DATA_DIR = ROOT / "data"
MODELS_DIR = ROOT / "models"


class PairDataset(Dataset):
    def __init__(self, jsonl_path: Path) -> None:
        self.rows: list[dict] = []
        with jsonl_path.open("r", encoding="utf-8") as f:
            for line in f:
                if line.strip():
                    self.rows.append(json.loads(line))

    def __len__(self) -> int:
        return len(self.rows)

    def __getitem__(self, idx: int) -> dict:
        return self.rows[idx]


def make_collate(tokenizer, max_length: int):
    def collate(batch: list[dict]) -> dict:
        queries = [b["query"] for b in batch]
        cands = [b["candidate"] for b in batch]
        labels = torch.tensor([float(b["label"]) for b in batch], dtype=torch.float32)
        enc = tokenizer(
            queries,
            cands,
            padding=True,
            truncation=True,
            max_length=max_length,
            return_tensors="pt",
        )
        enc["labels"] = labels
        enc["queries"] = queries
        return enc

    return collate


@torch.inference_mode()
def evaluate_val(model, loader, device: str, use_bf16: bool) -> dict[str, float]:
    model.eval()
    by_query: dict[str, list[tuple[float, int]]] = defaultdict(list)
    total_loss = 0.0
    n_items = 0
    loss_fn = torch.nn.BCEWithLogitsLoss()

    for batch in loader:
        labels = batch["labels"].to(device)
        queries = batch["queries"]
        inputs = {
            k: v.to(device)
            for k, v in batch.items()
            if k in ("input_ids", "attention_mask", "token_type_ids")
        }
        with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=use_bf16):
            logits = model(**inputs).logits.squeeze(-1)
            loss = loss_fn(logits, labels)

        total_loss += float(loss.item()) * len(labels)
        n_items += len(labels)
        probs = torch.sigmoid(logits).float().cpu().numpy()
        y_true = labels.cpu().numpy()
        for q, p, y in zip(queries, probs, y_true):
            by_query[q].append((float(p), int(y)))

    # Compute grouped R@1, MRR, and pairwise accuracy
    r1 = 0
    mrr = 0.0
    n_q = 0
    for q, scored in by_query.items():
        scored.sort(key=lambda x: x[0], reverse=True)
        labels_sorted = [y for _, y in scored]
        if 1 not in labels_sorted:
            continue
        n_q += 1
        rank = labels_sorted.index(1) + 1
        if rank == 1:
            r1 += 1
        mrr += 1.0 / rank

    return {
        "val_loss": total_loss / max(n_items, 1),
        "val_r1": r1 / max(n_q, 1),
        "val_mrr": mrr / max(n_q, 1),
        "val_queries": float(n_q),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", type=str, default=str(MODELS_DIR / "sapbert"))
    parser.add_argument("--train-file", type=str, default=str(DATA_DIR / "ce_train.jsonl"))
    parser.add_argument("--val-file", type=str, default=str(DATA_DIR / "ce_val.jsonl"))
    parser.add_argument("--out-dir", type=str, default=str(MODELS_DIR / "ce_best"))
    parser.add_argument("--epochs", type=int, default=4)
    parser.add_argument("--batch-size", type=int, default=64)
    parser.add_argument("--lr", type=float, default=3e-5)
    parser.add_argument("--max-length", type=int, default=96)
    parser.add_argument("--pos-weight", type=float, default=2.0)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)

    device = "cuda" if torch.cuda.is_available() else "cpu"
    use_bf16 = device == "cuda" and torch.cuda.is_bf16_supported()
    print(f"Device: {device} | bf16: {use_bf16} | Backbone: {args.model}")

    tokenizer = AutoTokenizer.from_pretrained(args.model)
    model = AutoModelForSequenceClassification.from_pretrained(
        args.model, num_labels=1, use_kernels=False
    ).to(device)

    train_ds = PairDataset(Path(args.train_file))
    val_ds = PairDataset(Path(args.val_file))
    collate = make_collate(tokenizer, max_length=args.max_length)

    train_loader = DataLoader(
        train_ds, batch_size=args.batch_size, shuffle=True, collate_fn=collate, num_workers=0
    )
    val_loader = DataLoader(
        val_ds, batch_size=args.batch_size * 2, shuffle=False, collate_fn=collate, num_workers=0
    )

    optimizer = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=0.01)
    total_steps = len(train_loader) * args.epochs
    scheduler = get_cosine_schedule_with_warmup(
        optimizer, num_warmup_steps=int(total_steps * 0.1), num_training_steps=total_steps
    )
    loss_fn = torch.nn.BCEWithLogitsLoss(
        pos_weight=torch.tensor([args.pos_weight], device=device)
    )

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    best_mrr = -1.0

    for epoch in range(1, args.epochs + 1):
        t0 = time.perf_counter()
        model.train()
        running_loss = 0.0
        steps = 0

        for batch in train_loader:
            labels = batch["labels"].to(device)
            inputs = {
                k: v.to(device)
                for k, v in batch.items()
                if k in ("input_ids", "attention_mask", "token_type_ids")
            }
            optimizer.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=use_bf16):
                logits = model(**inputs).logits.squeeze(-1)
                loss = loss_fn(logits, labels)

            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            optimizer.step()
            scheduler.step()

            running_loss += float(loss.item())
            steps += 1

        metrics = evaluate_val(model, val_loader, device, use_bf16)
        dt = time.perf_counter() - t0
        print(
            f"Epoch {epoch}/{args.epochs} ({dt:.1f}s) | "
            f"train_loss={running_loss/max(steps,1):.4f} | "
            f"val_loss={metrics['val_loss']:.4f} | "
            f"val_R@1={100*metrics['val_r1']:.1f}% | "
            f"val_MRR={metrics['val_mrr']:.4f}"
        )

        if metrics["val_mrr"] > best_mrr:
            best_mrr = metrics["val_mrr"]
            model.save_pretrained(out_dir)
            tokenizer.save_pretrained(out_dir)
            print(f"  -> Saved new best checkpoint to {out_dir} (val_MRR={best_mrr:.4f})")


if __name__ == "__main__":
    main()
