"""Evaluate the Stage 1 Recon3D pre-filter on the 1,000-metabolite benchmark."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import csv
import time
from collections import defaultdict
from pathlib import Path

from plain_to_recon.prefilter import ReconPrefilter
from plain_to_recon.recon_loader import load_recon3d

DATA_DIR = ROOT / "data"
RECON_PATH = DATA_DIR / "Recon3D.json"
TEST_CSV = DATA_DIR / "test_1000.csv"


def evaluate(pf: ReconPrefilter, rows: list[dict[str, str]], use_markers: bool = True) -> dict:
    stats = defaultdict(lambda: {"n": 0, "r1": 0, "r5": 0, "r10": 0, "r20": 0, "mrr": 0.0})
    misses: list[tuple[dict[str, str], list]] = []

    t0 = time.perf_counter()
    for row in rows:
        q = row["query"]
        true_id = row["true_base_id"]
        cat = "nodb_perturbed" if row["source"].startswith("nodb_perturbed") else row["source"]

        cands = pf.search(q, top_k=20, use_markers=use_markers)

        ids = [c.base_id for c in cands]
        rank = ids.index(true_id) + 1 if true_id in ids else None

        for key in ("ALL", cat):
            s = stats[key]
            s["n"] += 1
            if rank is not None:
                s["mrr"] += 1.0 / rank
                if rank <= 1:
                    s["r1"] += 1
                if rank <= 5:
                    s["r5"] += 1
                if rank <= 10:
                    s["r10"] += 1
                if rank <= 20:
                    s["r20"] += 1

        if rank is None or rank > 10:
            misses.append((row, cands[:3]))

    elapsed = time.perf_counter() - t0
    return {"stats": dict(stats), "elapsed": elapsed, "misses": misses}


def print_table(title: str, res: dict) -> None:
    print(f"\n=== {title} ({res['elapsed']:.2f}s total, {res['elapsed']*1000/res['stats']['ALL']['n']:.1f} ms/query) ===")
    print(f"{'Category':18s} | {'N':>4s} | {'R@1':>6s} | {'R@5':>6s} | {'R@10':>6s} | {'R@20':>6s} | {'MRR':>6s}")
    print("-" * 70)
    for key in ("ALL", "kegg_real_same", "kegg_real_diff", "nodb_perturbed"):
        if key not in res["stats"]:
            continue
        s = res["stats"][key]
        n = s["n"]
        print(
            f"{key:18s} | {n:4d} | "
            f"{100*s['r1']/n:5.1f}% | "
            f"{100*s['r5']/n:5.1f}% | "
            f"{100*s['r10']/n:5.1f}% | "
            f"{100*s['r20']/n:5.1f}% | "
            f"{s['mrr']/n:6.3f}"
        )


def main() -> None:
    mets = load_recon3d(RECON_PATH)
    pf = ReconPrefilter(mets)

    with TEST_CSV.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    res_no_mkr = evaluate(pf, rows, use_markers=False)
    res_with_mkr = evaluate(pf, rows, use_markers=True)

    print_table("Ablation: Pure Multi-kmer (No Marker Reward/Penalty)", res_no_mkr)
    print_table("Full Stage 1: Multi-kmer + Chemical Marker Reward/Penalty", res_with_mkr)

    print("\nSample 15 misses (not in Top-10) for Full Stage 1:")
    for row, top3 in res_with_mkr["misses"][:15]:
        top1_str = f"{top3[0].base_id} ({top3[0].recon_name}, {top3[0].final_score:+.2f})" if top3 else "NONE"
        print(
            f"  [{row['source']:16s}] Q={row['query']!r}\n"
            f"      TRUE: {row['true_base_id']} ({row['recon_name']})\n"
            f"      TOP1: {top1_str}"
        )


if __name__ == "__main__":
    main()
