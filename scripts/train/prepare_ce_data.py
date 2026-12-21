"""Prepare leakage-free Cross-Encoder training & validation datasets.

Balances TWO complementary sources (~50% / 50%):
  1. Recon3D training metabolites (1,618 train / 179 val, strictly excluding all
     1,000 test_1000.csv base_ids) with Stage 1 Hybrid + same-formula isomer hard negatives.
  2. Real biochemical semantic synonyms (IUPAC <-> trivial <-> abbreviation) from
     non-test KEGG compounds (~18,000 compounds in kegg_compounds.tsv), strictly
     excluding any KEGG ID or name appearing in test_1000.csv, with SapBERT hard negatives.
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
import random
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

from scripts.data.build_test_dataset import _perturb_nodb_name, load_kegg_names
from plain_to_recon.chem_normalizer import expand_variants
from plain_to_recon.recon_loader import ReconMetabolite, load_recon3d
from plain_to_recon.stage1_hybrid import DEFAULT_SYNONYMS, HybridStage1Retriever

DATA_DIR = ROOT / "data"
RECON_PATH = DATA_DIR / "Recon3D.json"
KEGG_PATH = DATA_DIR / "kegg_compounds.tsv"
TEST_CSV = DATA_DIR / "test_1000.csv"
EVAL_CSV = DATA_DIR / "eval_queries.csv"
TRAIN_OUT = DATA_DIR / "ce_train.jsonl"
VAL_OUT = DATA_DIR / "ce_val.jsonl"


def _build_positive_queries(
    m: ReconMetabolite,
    kegg: dict[str, list[str]],
    rng: random.Random,
    max_kegg: int = 4,
    max_aug: int = 3,
) -> list[tuple[str, str]]:
    """Return list of (query_text, source_tag) positive queries for metabolite m."""
    queries: list[tuple[str, str]] = []
    seen_lower: set[str] = set()

    def add(q: str, tag: str) -> None:
        q = q.strip()
        ql = q.lower()
        if len(q) >= 2 and ql not in seen_lower:
            seen_lower.add(ql)
            queries.append((q, tag))

    # 1. Real external KEGG synonyms
    kegg_names: list[str] = []
    for kid in m.annotations.get("kegg.compound", []):
        kegg_names.extend(kegg.get(kid, []))
    diff_kegg = [
        n for n in kegg_names
        if n.lower().strip() != m.clean_name.lower().strip()
        and n.lower().strip() != m.name.lower().strip()
    ]
    rng.shuffle(diff_kegg)
    for kn in diff_kegg[:max_kegg]:
        add(kn, "kegg_syn")

    # 2. Rule-based chemical variants
    rule_vars = [
        v for v in expand_variants(m.clean_name, bigg_id=None, max_variants=8)
        if v != m.clean_name.lower()
    ]
    rng.shuffle(rule_vars)
    for rv in rule_vars[:2]:
        add(rv, "rule_var")

    # 3. Realistic metabolomics perturbations
    for _ in range(max_aug):
        if len(m.clean_name) >= 5:
            p_q, _ = _perturb_nodb_name(m.clean_name, rng)
            add(p_q, "perturbed")

    # 4. Exact match anchor
    if not queries or rng.random() < 0.40:
        add(m.clean_name, "exact")

    return queries


def _build_kegg_semantic_pairs(
    kegg: dict[str, list[str]],
    forbidden_kegg_ids: set[str],
    forbidden_names_lower: set[str],
    dense_encoder,
    rng: random.Random,
    n_train_pos: int = 6000,
    n_val_pos: int = 600,
    negs_per_pos: int = 5,
) -> tuple[list[dict], list[dict]]:
    """Mine real semantic synonym pairs + SapBERT hard negatives from non-test KEGG compounds."""
    eligible: list[tuple[str, list[str]]] = []
    for cid, names in kegg.items():
        if cid in forbidden_kegg_ids:
            continue
        clean = [n.strip() for n in names if len(n.strip()) >= 3]
        if len(clean) < 2:
            continue
        if any(n.lower() in forbidden_names_lower for n in clean):
            continue
        eligible.append((cid, clean))

    rng.shuffle(eligible)
    val_pool = eligible[:n_val_pos]
    train_pool = eligible[n_val_pos:]

    # Build candidate pool of primary KEGG names for hard-negative mining
    all_cids = [cid for cid, _ in eligible]
    all_primary = [names[0] for _, names in eligible]
    print(f"Encoding {len(all_primary)} non-test KEGG compounds for semantic hard-negative mining...")
    pool_embs = dense_encoder.encode(all_primary, batch_size=256)

    def mine_split(pool: list[tuple[str, list[str]]], max_pos: int) -> list[dict]:
        pos_items: list[tuple[str, str, str]] = []  # (cid, query, cand)
        for cid, names in pool:
            if len(pos_items) >= max_pos:
                break
            primary = names[0]
            alts = [n for n in names[1:] if n.lower() != primary.lower()]
            if not alts:
                continue
            # Randomly swap direction (alt -> primary or primary -> alt) so model is symmetric
            alt = rng.choice(alts)
            if rng.random() < 0.7:
                pos_items.append((cid, alt, primary))
            else:
                pos_items.append((cid, primary, alt))
            # Occasionally add a second synonym pair for compounds with >=3 names
            if len(alts) >= 2 and len(pos_items) < max_pos and rng.random() < 0.4:
                alt2 = rng.choice([a for a in alts if a != alt])
                pos_items.append((cid, alt2, primary))

        q_texts = [q for _, q, _ in pos_items]
        q_embs = dense_encoder.encode(q_texts, batch_size=256)

        examples: list[dict] = []
        # Process similarity matrix in chunks to keep RAM tiny
        chunk_size = 512
        for start in range(0, len(pos_items), chunk_size):
            end = min(start + chunk_size, len(pos_items))
            sims = q_embs[start:end] @ pool_embs.T
            for i, (cid, q_text, cand_text) in enumerate(pos_items[start:end]):
                examples.append(
                    {
                        "query": q_text,
                        "candidate": cand_text,
                        "label": 1,
                        "base_id": cid,
                        "source": "kegg_external_sem",
                        "pair_type": "positive",
                    }
                )
                row_sim = sims[i]
                top_idx = np.argpartition(-row_sim, negs_per_pos + 6)[: negs_per_pos + 6]
                top_idx = top_idx[np.argsort(-row_sim[top_idx])]

                neg_added = 0
                seen_cands = {cand_text.lower(), q_text.lower()}
                for idx in top_idx:
                    if neg_added >= negs_per_pos:
                        break
                    neg_cid = all_cids[int(idx)]
                    neg_name = all_primary[int(idx)]
                    if neg_cid == cid or neg_name.lower() in seen_cands:
                        continue
                    seen_cands.add(neg_name.lower())
                    examples.append(
                        {
                            "query": q_text,
                            "candidate": neg_name,
                            "label": 0,
                            "base_id": neg_cid,
                            "source": "kegg_external_sem",
                            "pair_type": "kegg_dense_neg",
                        }
                    )
                    neg_added += 1
        return examples

    sem_train = mine_split(train_pool, n_train_pos)
    sem_val = mine_split(val_pool, n_val_pos)
    return sem_train, sem_val


def main(
    seed: int = 123,
    negs_per_pos: int = 5,
    train_out: Path = TRAIN_OUT,
    val_out: Path = VAL_OUT,
    use_chebi: bool = False,
) -> None:
    rng = random.Random(seed)
    t0 = time.perf_counter()

    mets = load_recon3d(RECON_PATH)
    met_by_id = {m.base_id: m for m in mets}
    kegg = load_kegg_names(KEGG_PATH)

    # Strictly collect all held-out test base_ids, KEGG IDs, and names
    test_ids: set[str] = set()
    forbidden_kegg_ids: set[str] = set()
    forbidden_names_lower: set[str] = set()
    with TEST_CSV.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            bid = r["true_base_id"]
            test_ids.add(bid)
            forbidden_names_lower.add(r["query"].strip().lower())
            forbidden_names_lower.add(r["recon_name"].strip().lower())
            if bid in met_by_id:
                for kid in met_by_id[bid].annotations.get("kegg.compound", []):
                    forbidden_kegg_ids.add(kid)

    # Also forbid every query of the corrected evaluation set (eval_queries.csv), in particular
    # the out-of-Recon3D KEGG decoys: they must never appear in KEGG semantic training pairs.
    if EVAL_CSV.exists():
        with EVAL_CSV.open("r", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                forbidden_names_lower.add(r["query"].strip().lower())

    usable_mets = [
        m for m in mets
        if m.base_id not in test_ids and len(m.clean_name) >= 2
    ]
    rng.shuffle(usable_mets)

    val_count = max(150, int(len(usable_mets) * 0.10))
    val_mets = usable_mets[:val_count]
    train_mets = usable_mets[val_count:]

    print(
        f"Recon3D mets: {len(mets)} | Held-out test: {len(test_ids)} "
        f"(forbidden KEGG IDs: {len(forbidden_kegg_ids)}) | "
        f"Train mets: {len(train_mets)} | Val mets: {len(val_mets)}"
    )

    by_formula: dict[str, list[ReconMetabolite]] = defaultdict(list)
    for m in mets:
        if m.formula:
            by_formula[m.formula].append(m)

    split_queries: dict[str, list[tuple[ReconMetabolite, str, str]]] = {"train": [], "val": []}
    for split_name, split_mets in (("train", train_mets), ("val", val_mets)):
        for m in split_mets:
            for q_text, tag in _build_positive_queries(m, kegg, rng):
                split_queries[split_name].append((m, q_text, tag))

    print(
        f"Recon3D positive queries -> train: {len(split_queries['train'])}, "
        f"val: {len(split_queries['val'])}"
    )

    # The original ce_train/ce_val were mined before the ChEBI layer existed; keep that default
    retriever = HybridStage1Retriever(
        metabolites=mets, synonyms_path=DEFAULT_SYNONYMS if use_chebi else None
    )

    # Part A: Recon3D pairs with Stage 1 + isomer hard negatives
    recon_examples: dict[str, list[dict]] = {"train": [], "val": []}
    for split_name in ("train", "val"):
        items = split_queries[split_name]
        q_texts = [x[1] for x in items]
        stage1_lists = retriever.retrieve_batch(q_texts, top_k=20, pool_k=30)

        for (true_m, q_text, tag), cands in zip(items, stage1_lists):
            cand_text = true_m.clean_name or true_m.name
            recon_examples[split_name].append(
                {
                    "query": q_text,
                    "candidate": cand_text,
                    "label": 1,
                    "base_id": true_m.base_id,
                    "source": tag,
                    "pair_type": "positive",
                }
            )
            picked_neg_ids: set[str] = {true_m.base_id}
            neg_added = 0

            if true_m.formula:
                isomers = [
                    im for im in by_formula[true_m.formula]
                    if im.base_id not in picked_neg_ids and im.clean_name.lower() != cand_text.lower()
                ]
                if isomers:
                    iso = rng.choice(isomers)
                    picked_neg_ids.add(iso.base_id)
                    recon_examples[split_name].append(
                        {
                            "query": q_text,
                            "candidate": iso.clean_name or iso.name,
                            "label": 0,
                            "base_id": iso.base_id,
                            "source": tag,
                            "pair_type": "isomer_neg",
                        }
                    )
                    neg_added += 1

            for c in cands:
                if neg_added >= negs_per_pos:
                    break
                if c.base_id in picked_neg_ids or c.clean_name.lower() == cand_text.lower():
                    continue
                picked_neg_ids.add(c.base_id)
                recon_examples[split_name].append(
                    {
                        "query": q_text,
                        "candidate": c.clean_name or c.recon_name,
                        "label": 0,
                        "base_id": c.base_id,
                        "source": tag,
                        "pair_type": f"stage1_{c.source}_neg",
                    }
                )
                neg_added += 1

    # Part B: Non-test KEGG semantic synonym pairs (~50% semantic balance!)
    sem_train, sem_val = _build_kegg_semantic_pairs(
        kegg=kegg,
        forbidden_kegg_ids=forbidden_kegg_ids,
        forbidden_names_lower=forbidden_names_lower,
        dense_encoder=retriever.dense,
        rng=rng,
        n_train_pos=6000,
        n_val_pos=600,
        negs_per_pos=negs_per_pos,
    )

    all_train = recon_examples["train"] + sem_train
    all_val = recon_examples["val"] + sem_val
    rng.shuffle(all_train)

    for split_name, out_path, data in (
        ("train", train_out, all_train),
        ("val", val_out, all_val),
    ):
        with out_path.open("w", encoding="utf-8") as f:
            for ex in data:
                f.write(json.dumps(ex, ensure_ascii=False) + "\n")
        n_pos = sum(1 for e in data if e["label"] == 1)
        n_sem = sum(1 for e in data if e["label"] == 1 and "kegg" in e["source"])
        print(
            f"Saved {split_name:5s} -> {out_path} ({len(data)} pairs: {n_pos} pos "
            f"[semantic KEGG: {n_sem} ({100*n_sem/max(n_pos,1):.1f}%)], {len(data)-n_pos} neg)"
        )

    print(f"Balanced data preparation finished in {time.perf_counter() - t0:.1f}s.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--train-out", default=str(TRAIN_OUT))
    ap.add_argument("--val-out", default=str(VAL_OUT))
    ap.add_argument("--use-chebi", action="store_true", help="Mine Stage 1 negatives with ChEBI synonyms")
    a = ap.parse_args()
    main(train_out=Path(a.train_out), val_out=Path(a.val_out), use_chebi=a.use_chebi)
