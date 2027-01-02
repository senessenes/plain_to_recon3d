"""Build the corrected evaluation splits from test_1000.csv.

Why this exists (see results/deney_raporu.md, section "Düzeltilmiş Değerlendirme Protokolü"):
  * test_1000.csv was used both for tuning (T2 penalty, slot layout, interleave ratio,
    K, fusion weights, tau) and for reporting. From now on it is split into a DEV part
    (all tuning / threshold selection happens here) and a locked TEST part.
  * Hungarian assignment assumed every query is a different metabolite, which is only
    true by construction of test_1000.csv. A DUP set adds a second, different name for
    some of the same metabolites so the cost of the 1-to-1 constraint becomes visible.
  * Open-world decoys are rebuilt with a new seed, split into disjoint dev/test halves,
    and filtered so that none of them is actually a Recon3D compound under another name
    and none of them was seen in Cross-Encoder training.

Outputs (all in data/):
  eval_queries.csv  columns: split, kind, query, true_base_id, recon_name, source
      kind = "main" (original test_1000 row), "dup" (second name of a main metabolite),
             "decoy" (out-of-Recon3D compound, true_base_id empty)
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
from collections import defaultdict
from pathlib import Path

from scripts.data.build_test_dataset import _perturb_nodb_name, load_kegg_names
from plain_to_recon.chem_normalizer import expand_variants, normalize_text
from plain_to_recon.recon_loader import load_recon3d

DATA_DIR = ROOT / "data"
RECON_PATH = DATA_DIR / "Recon3D.json"
KEGG_PATH = DATA_DIR / "kegg_compounds.tsv"
TEST_CSV = DATA_DIR / "test_1000.csv"
CHEBI_JSON = DATA_DIR / "recon3d_chebi_synonyms.json"
TRAIN_FILES = [DATA_DIR / "ce_train.jsonl", DATA_DIR / "ce_val.jsonl"]
OUT_CSV = DATA_DIR / "eval_queries.csv"

DEV_FRACTION = 0.30
DUP_FRACTION = 0.15
N_DECOYS_PER_SPLIT = 200
SEED = 2026


def _category(source: str) -> str:
    return "nodb_perturbed" if source.startswith("nodb_perturbed") else source


def _seen_in_training() -> set[str]:
    """Normalized query and candidate texts the Cross-Encoder saw during training/validation."""
    seen: set[str] = set()
    for path in TRAIN_FILES:
        if not path.exists():
            continue
        with path.open("r", encoding="utf-8") as f:
            for line in f:
                if line.strip():
                    d = json.loads(line)
                    seen.add(normalize_text(d["query"]))
                    seen.add(normalize_text(d["candidate"]))
    return seen


def main() -> None:
    rng = random.Random(SEED)
    mets = load_recon3d(RECON_PATH)
    met_by_id = {m.base_id: m for m in mets}
    kegg = load_kegg_names(KEGG_PATH)
    chebi = json.loads(CHEBI_JSON.read_text(encoding="utf-8")) if CHEBI_JSON.exists() else {}

    with TEST_CSV.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    # Queries whose exact (normalized) text appears in CE training queries -> drop from eval.
    train_queries: set[str] = set()
    for path in TRAIN_FILES:
        if path.exists():
            with path.open("r", encoding="utf-8") as f:
                for line in f:
                    if line.strip():
                        train_queries.add(normalize_text(json.loads(line)["query"]))
    dropped = [r for r in rows if normalize_text(r["query"]) in train_queries]
    rows = [r for r in rows if normalize_text(r["query"]) not in train_queries]

    # 1. Stratified DEV / TEST split
    by_cat: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        by_cat[_category(r["source"])].append(r)
    out: list[dict] = []
    for cat in sorted(by_cat):
        items = by_cat[cat]
        rng.shuffle(items)
        n_dev = round(len(items) * DEV_FRACTION)
        for i, r in enumerate(items):
            out.append(
                {
                    "split": "dev" if i < n_dev else "test",
                    "kind": "main",
                    "query": r["query"],
                    "true_base_id": r["true_base_id"],
                    "recon_name": r["recon_name"],
                    "source": r["source"],
                }
            )

    # 2. DUP queries: a second, different name for ~15% of the metabolites in each split
    dup_rows: list[dict] = []
    for split in ("dev", "test"):
        mains = [r for r in out if r["split"] == split]
        rng.shuffle(mains)
        target = round(len(mains) * DUP_FRACTION)
        for r in mains:
            if sum(1 for d in dup_rows if d["split"] == split) >= target:
                break
            m = met_by_id[r["true_base_id"]]
            taken = {normalize_text(r["query"]), normalize_text(m.clean_name)}
            second: str | None = None
            src = ""
            if r["source"].startswith("kegg"):
                names = [n for kid in m.annotations.get("kegg.compound", []) for n in kegg.get(kid, [])]
                names = [n for n in names if len(n) >= 3 and normalize_text(n) not in taken]
                if names:
                    second, src = rng.choice(names), "dup_kegg"
            else:
                for _ in range(10):
                    p, ops = _perturb_nodb_name(m.clean_name, rng)
                    if normalize_text(p) not in taken:
                        second, src = p, f"dup_nodb:{ops}"
                        break
            if second and normalize_text(second) not in train_queries:
                dup_rows.append(
                    {
                        "split": split,
                        "kind": "dup",
                        "query": second,
                        "true_base_id": m.base_id,
                        "recon_name": m.name,
                        "source": src,
                    }
                )
    out.extend(dup_rows)

    # 3. Decoys: out-of-Recon3D KEGG compounds, verified not to be Recon3D compounds under
    #    another name (Recon3D names, rule variants, ChEBI synonyms) and unseen in CE training.
    recon_kegg_ids = {kid for m in mets for kid in m.annotations.get("kegg.compound", [])}
    recon_texts: set[str] = set()
    for m in mets:
        recon_texts.update(expand_variants(m.clean_name))
        recon_texts.add(normalize_text(m.name))
    for syns in chebi.values():
        recon_texts.update(normalize_text(s) for s in syns)
    seen_train = _seen_in_training()
    eval_texts = {normalize_text(r["query"]) for r in out}

    pool: list[str] = []
    for cid, names in kegg.items():
        if cid in recon_kegg_ids:
            continue
        norm_names = {normalize_text(n) for n in names}
        if norm_names & recon_texts:  # same compound present in Recon3D under another name
            continue
        primary = names[0]
        np_ = normalize_text(primary)
        if len(primary) < 5 or np_ in seen_train or np_ in eval_texts:
            continue
        pool.append(primary)
    rng.shuffle(pool)
    for i, name in enumerate(pool[: 2 * N_DECOYS_PER_SPLIT]):
        out.append(
            {
                "split": "dev" if i < N_DECOYS_PER_SPLIT else "test",
                "kind": "decoy",
                "query": name,
                "true_base_id": "",
                "recon_name": "",
                "source": "decoy_kegg",
            }
        )

    with OUT_CSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["split", "kind", "query", "true_base_id", "recon_name", "source"])
        w.writeheader()
        w.writerows(out)

    print(f"Dropped {len(dropped)} test_1000 rows whose query text also appears as a CE training query:")
    for r in dropped:
        print(f"   {r['query']!r} -> {r['true_base_id']}")
    print(f"Saved {len(out)} rows -> {OUT_CSV}")
    for split in ("dev", "test"):
        for kind in ("main", "dup", "decoy"):
            sub = [r for r in out if r["split"] == split and r["kind"] == kind]
            cats: dict[str, int] = defaultdict(int)
            for r in sub:
                cats[_category(r["source"]).split(":")[0]] += 1
            print(f"  {split:4s} {kind:5s}: {len(sub):4d}  {dict(cats)}")


if __name__ == "__main__":
    main()
