"""Benchmark Sparse (Multi-kmer + Markers) + Dense (SapBERT Bi-Encoder) Hybrid Stage 1."""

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

from plain_to_recon.chem_markers import extract_markers, score_marker_compatibility
from plain_to_recon.dense_retriever import SapBERTRetriever
from plain_to_recon.prefilter import ReconPrefilter
from plain_to_recon.recon_loader import load_recon3d

DATA_DIR = ROOT / "data"
RECON_PATH = DATA_DIR / "Recon3D.json"
TEST_CSV = DATA_DIR / "test_1000.csv"
EMB_CACHE = DATA_DIR / "recon3d_sapbert_fp16.npz"


def score_ranking(ranked_lists: list[list[str]], rows: list[dict[str, str]]) -> dict:
    stats = defaultdict(
        lambda: {"n": 0, "r1": 0, "r5": 0, "r10": 0, "r15": 0, "r20": 0, "r30": 0, "mrr": 0.0}
    )
    misses: list[tuple[dict[str, str], list[str]]] = []

    for row, ids in zip(rows, ranked_lists):
        true_id = row["true_base_id"]
        cat = "nodb_perturbed" if row["source"].startswith("nodb_perturbed") else row["source"]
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
                if rank <= 15:
                    s["r15"] += 1
                if rank <= 20:
                    s["r20"] += 1
                if rank <= 30:
                    s["r30"] += 1

        if rank is None or rank > 20:
            misses.append((row, ids[:3]))

    return {"stats": dict(stats), "misses": misses}


def print_summary(name: str, res: dict) -> None:
    a = res["stats"]["ALL"]
    kd = res["stats"]["kegg_real_diff"]
    nd = res["stats"]["nodb_perturbed"]
    print(
        f"{name:32s} | "
        f"R@1={100*a['r1']/a['n']:5.1f}% "
        f"R@10={100*a['r10']/a['n']:5.1f}% "
        f"R@15={100*a['r15']/a['n']:5.1f}% "
        f"R@20={100*a['r20']/a['n']:5.1f}% "
        f"R@30={100*a['r30']/a['n']:5.1f}% | "
        f"DIFF@15={100*kd['r15']/kd['n']:5.1f}% "
        f"DIFF@20={100*kd['r20']/kd['n']:5.1f}% | "
        f"NODB@15={100*nd['r15']/nd['n']:5.1f}%"
    )


def main() -> None:
    mets = load_recon3d(RECON_PATH)
    met_by_id = {m.base_id: m for m in mets}
    met_idx_map = {m.base_id: i for i, m in enumerate(mets)}

    with TEST_CSV.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    queries = [r["query"] for r in rows]

    print("1) Running Sparse Pre-filter (Multi-kmer + Markers)...")
    t0 = time.perf_counter()
    pf = ReconPrefilter(mets)
    sparse_hits = [pf.search(q, top_k=40, hybrid_pure_slots=0) for q in queries]
    print(f"   Sparse 1000 queries done in {time.perf_counter() - t0:.2f}s")

    print("2) Loading SapBERT Bi-Encoder & encoding Recon3D + 1000 queries...")
    t1 = time.perf_counter()
    dense = SapBERTRetriever(mets, cache_path=EMB_CACHE)
    t_load = time.perf_counter() - t1
    t2 = time.perf_counter()
    dense_hits = dense.search_batch(queries, top_k=40)
    t_dense = time.perf_counter() - t2
    print(
        f"   SapBERT loaded/indexed in {t_load:.2f}s ({dense.device}); "
        f"1000 queries encoded & searched in {t_dense:.2f}s ({t_dense*1000/len(queries):.2f} ms/query)\n"
    )

    # 1. Sparse only
    sparse_ids = [[c.base_id for c in hits] for hits in sparse_hits]

    # 2. Dense only
    dense_ids = [[h.base_id for h in hits] for hits in dense_hits]

    # 3. Dense + Chemical Markers
    dense_mkr_ids: list[list[str]] = []
    for q, hits in zip(queries, dense_hits):
        qm = extract_markers(q)
        scored = []
        for h in hits:
            ms = score_marker_compatibility(
                qm, pf.met_markers[h.met_idx], tier2_penalty=0.04
            )
            scored.append((h.score + 0.6 * ms.adjustment, h.base_id))
        scored.sort(key=lambda x: x[0], reverse=True)
        dense_mkr_ids.append([bid for _, bid in scored])

    # 4. Hybrid RRF (Sparse + Dense)
    rrf_ids: list[list[str]] = []
    rrf_k = 20
    for s_list, d_list in zip(sparse_ids, dense_ids):
        scores: dict[str, float] = defaultdict(float)
        for rank, bid in enumerate(s_list, 1):
            scores[bid] += 1.0 / (rrf_k + rank)
        for rank, bid in enumerate(d_list, 1):
            scores[bid] += 1.0 / (rrf_k + rank)
        ranked = [bid for bid, _ in sorted(scores.items(), key=lambda x: x[1], reverse=True)]
        rrf_ids.append(ranked[:40])

    # 5. Interleaved Union (2 Dense : 1 Sparse) — maximizes recall at every K
    interleave_ids: list[list[str]] = []
    for s_list, d_list in zip(sparse_ids, dense_ids):
        merged: list[str] = []
        seen: set[str] = set()
        di, si = 0, 0
        while len(merged) < 40 and (di < len(d_list) or si < len(s_list)):
            # Take 2 from Dense, 1 from Sparse
            for _ in range(2):
                while di < len(d_list) and d_list[di] in seen:
                    di += 1
                if di < len(d_list) and len(merged) < 40:
                    merged.append(d_list[di])
                    seen.add(d_list[di])
                    di += 1
            while si < len(s_list) and s_list[si] in seen:
                si += 1
            if si < len(s_list) and len(merged) < 40:
                merged.append(s_list[si])
                seen.add(s_list[si])
                si += 1
        interleave_ids.append(merged)

    # 6. Hybrid Score Fusion (0.55 * dense + 0.45 * sparse_kmer + marker_adj)
    score_fusion_ids: list[list[str]] = []
    for q, s_hits, d_hits in zip(queries, sparse_hits, dense_hits):
        qm = extract_markers(q)
        s_map = {c.base_id: c.kmer_score for c in s_hits}
        d_map = {h.base_id: h.score for h in d_hits}
        all_bids = set(s_map) | set(d_map)
        fused = []
        for bid in all_bids:
            s_sc = s_map.get(bid, 0.0)
            d_sc = d_map.get(bid, 0.0)
            ms = score_marker_compatibility(
                qm, pf.met_markers[met_idx_map[bid]], tier2_penalty=0.04
            )
            total = 0.55 * d_sc + 0.45 * s_sc + 0.35 * ms.adjustment
            fused.append((total, bid))
        fused.sort(key=lambda x: x[0], reverse=True)
        score_fusion_ids.append([bid for _, bid in fused[:40]])

    print("=" * 136)
    res_sparse = score_ranking(sparse_ids, rows)
    res_dense = score_ranking(dense_ids, rows)
    res_dense_mkr = score_ranking(dense_mkr_ids, rows)
    res_rrf = score_ranking(rrf_ids, rows)
    res_inter = score_ranking(interleave_ids, rows)
    res_fusion = score_ranking(score_fusion_ids, rows)

    print_summary("1. Sparse Only (kmer+mkr)", res_sparse)
    print_summary("2. Dense Only (SapBERT)", res_dense)
    print_summary("3. Dense + Markers", res_dense_mkr)
    print_summary("4. Hybrid RRF (Sparse+Dense)", res_rrf)
    print_summary("5. Interleaved (2 Dense:1 Spr)", res_inter)
    print_summary("6. Hybrid Score Fusion", res_fusion)
    print("=" * 136)

    print("\nSample 10 remaining misses (not in Top-10) for Hybrid RRF (Sparse+Dense):")
    for row, top3 in res_rrf["misses"][:10]:
        t1 = f"{top3[0]} ({met_by_id[top3[0]].name})" if top3 else "NONE"
        print(
            f"  [{row['source']:16s}] Q={row['query']!r}\n"
            f"      TRUE: {row['true_base_id']} ({row['recon_name']})\n"
            f"      TOP1: {t1}"
        )


if __name__ == "__main__":
    main()
