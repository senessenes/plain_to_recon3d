"""Train Stage 2 Cross-Encoder with Listwise Cross-Entropy (InfoNCE) + Auxiliary BCE.

Eliminates global shortcut biases (e.g., short acronyms beating exact matches) by
explicitly contrasting the 1 positive against 7 hard negatives within each query.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import argparse
import json
import time
from pathlib import Path

import numpy as np
import torch
import torch.nn.functional as F
from torch.utils.data import DataLoader, Dataset
from transformers import AutoModelForSequenceClassification, AutoTokenizer, get_cosine_schedule_with_warmup

DATA_DIR = ROOT / "data"
MODELS_DIR = ROOT / "models"


class ListwiseDataset(Dataset):
    def __init__(self, jsonl_path: Path) -> None:
        self.groups: list[dict] = []
        with jsonl_path.open("r", encoding="utf-8") as f:
            for line in f:
                if line.strip():
                    self.groups.append(json.loads(line))

    def __len__(self) -> int:
        return len(self.groups)

    def __getitem__(self, idx: int) -> dict:
        return self.groups[idx]


def make_collate(tokenizer, max_length: int):
    def collate(batch: list[dict]) -> dict:
        group_size = len(batch[0]["candidates"])
        flat_q: list[str] = []
        flat_c: list[str] = []
        for g in batch:
            q = g["query"]
            for c in g["candidates"]:
                flat_q.append(q)
                flat_c.append(c)
        enc = tokenizer(
            flat_q,
            flat_c,
            padding=True,
            truncation=True,
            max_length=max_length,
            return_tensors="pt",
        )
        enc["batch_groups"] = len(batch)
        enc["group_size"] = group_size
        return enc

    return collate


@torch.inference_mode()
def evaluate_val(model, loader, device: str, use_bf16: bool, bce_weight: float) -> dict[str, float]:
    model.eval()
    total_loss = 0.0
    n_groups = 0
    r1 = 0
    mrr = 0.0

    for batch in loader:
        B = batch["batch_groups"]
        K = batch["group_size"]
        inputs = {
            k: v.to(device)
            for k, v in batch.items()
            if k in ("input_ids", "attention_mask", "token_type_ids")
        }
        with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=use_bf16):
            logits = model(**inputs).logits.view(B, K)
            targets = torch.zeros(B, dtype=torch.long, device=device)
            ce_loss = F.cross_entropy(logits, targets)
            bce_targets = torch.zeros_like(logits)
            bce_targets[:, 0] = 1.0
            bce_loss = F.binary_cross_entropy_with_logits(logits, bce_targets)
            loss = ce_loss + bce_weight * bce_loss

        total_loss += float(loss.item()) * B
        n_groups += B

        lg_np = logits.float().cpu().numpy()
        for row in lg_np:
            order = np.argsort(-row)
            rank = int(np.where(order == 0)[0][0]) + 1
            if rank == 1:
                r1 += 1
            mrr += 1.0 / rank

    return {
        "val_loss": total_loss / max(n_groups, 1),
        "val_r1": r1 / max(n_groups, 1),
        "val_mrr": mrr / max(n_groups, 1),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", type=str, default=str(MODELS_DIR / "sapbert"))
    parser.add_argument("--train-file", type=str, default=str(DATA_DIR / "ce_listwise_train.jsonl"))
    parser.add_argument("--val-file", type=str, default=str(DATA_DIR / "ce_listwise_val.jsonl"))
    parser.add_argument("--out-dir", type=str, default=str(MODELS_DIR / "ce_listwise"))
    parser.add_argument("--epochs", type=int, default=3)
    parser.add_argument("--group-batch-size", type=int, default=16)  # 16*8 = 128 pairs/step
    parser.add_argument("--lr", type=float, default=2e-5)
    parser.add_argument("--bce-weight", type=float, default=0.35)
    parser.add_argument("--max-length", type=int, default=96)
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

    train_ds = ListwiseDataset(Path(args.train_file))
    val_ds = ListwiseDataset(Path(args.val_file))
    collate = make_collate(tokenizer, max_length=args.max_length)

    train_loader = DataLoader(
        train_ds, batch_size=args.group_batch_size, shuffle=True, collate_fn=collate, num_workers=0
    )
    val_loader = DataLoader(
        val_ds, batch_size=args.group_batch_size * 2, shuffle=False, collate_fn=collate, num_workers=0
    )

    optimizer = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=0.01)
    total_steps = len(train_loader) * args.epochs
    scheduler = get_cosine_schedule_with_warmup(
        optimizer, num_warmup_steps=int(total_steps * 0.1), num_training_steps=total_steps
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
            B = batch["batch_groups"]
            K = batch["group_size"]
            inputs = {
                k: v.to(device)
                for k, v in batch.items()
                if k in ("input_ids", "attention_mask", "token_type_ids")
            }
            optimizer.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=use_bf16):
                logits = model(**inputs).logits.view(B, K)
                targets = torch.zeros(B, dtype=torch.long, device=device)
                ce_loss = F.cross_entropy(logits, targets)
                bce_targets = torch.zeros_like(logits)
                bce_targets[:, 0] = 1.0
                bce_loss = F.binary_cross_entropy_with_logits(logits, bce_targets)
                loss = ce_loss + args.bce_weight * bce_loss

            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            optimizer.step()
            scheduler.step()

            running_loss += float(loss.item())
            steps += 1

        metrics = evaluate_val(model, val_loader, device, use_bf16, args.bce_weight)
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
