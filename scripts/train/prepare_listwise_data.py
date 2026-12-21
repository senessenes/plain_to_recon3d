"""Convert mined pairs into Listwise (1 pos + 7 hard negs) groups with BiGG ID formatting
and explicit anti-acronym-shortcut negatives.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import argparse
import json
import random
from pathlib import Path

from plain_to_recon.recon_loader import format_candidate_text, load_recon3d

DATA_DIR = ROOT / "data"
RECON_PATH = DATA_DIR / "Recon3D.json"
IN_TRAIN = DATA_DIR / "ce_train.jsonl"
IN_VAL = DATA_DIR / "ce_val.jsonl"
OUT_TRAIN = DATA_DIR / "ce_listwise_train.jsonl"
OUT_VAL = DATA_DIR / "ce_listwise_val.jsonl"


def convert_split(
    in_path: Path,
    out_path: Path,
    met_by_id: dict,
    short_acronyms: list[tuple[str, str, str]],
    all_recon_texts: list[tuple[str, str, str]],
    group_size: int = 8,
    seed: int = 42,
) -> None:
    rng = random.Random(seed)

    # Group consecutive positive + its negatives by (query, source)
    # Note: in ce_train.jsonl rows were shuffled, so group by (query, source)
    pos_by_key: dict[tuple[str, str], dict] = {}
    negs_by_key: dict[tuple[str, str], list[dict]] = {}

    with in_path.open("r", encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            d = json.loads(line)
            key = (d["query"], d["source"])
            if d["label"] == 1:
                pos_by_key[key] = d
            else:
                negs_by_key.setdefault(key, []).append(d)

    def fmt(d: dict) -> str:
        bid = d["base_id"]
        if bid in met_by_id:
            return format_candidate_text(met_by_id[bid])
        return d["candidate"]

    groups: list[dict] = []
    for key, pos in pos_by_key.items():
        q = pos["query"]
        pos_text = fmt(pos)
        pos_bid = pos["base_id"]
        seen_texts = {pos_text.lower(), q.lower()}
        # KEGG semantic groups have no BiGG IDs on their own candidates. If Recon3D decoys
        # carried a "(bigg_id)" suffix there, the suffix alone would identify the negatives
        # (shortcut). In those groups decoys are therefore added as plain names.
        decoy_col = 1 if pos_bid in met_by_id else 2

        cands = [pos_text]
        # 1. Add mined hard negatives (Stage 1 / isomer / KEGG dense)
        for neg in negs_by_key.get(key, []):
            if len(cands) >= group_size - 1:
                break
            nt = fmt(neg)
            if neg["base_id"] != pos_bid and nt.lower() not in seen_texts:
                seen_texts.add(nt.lower())
                cands.append(nt)

        # 2. Explicitly inject 1 short-acronym decoy (destroys DCDP/UMP/CDP shortcut bias!)
        for _ in range(10):
            entry = rng.choice(short_acronyms)
            s_bid, s_txt = entry[0], entry[decoy_col]
            if s_bid != pos_bid and s_txt.lower() not in seen_texts:
                seen_texts.add(s_txt.lower())
                cands.append(s_txt)
                break

        # 3. Pad to exact group_size with random Recon3D metabolites if needed
        while len(cands) < group_size:
            entry = rng.choice(all_recon_texts)
            r_bid, r_txt = entry[0], entry[decoy_col]
            if r_bid != pos_bid and r_txt.lower() not in seen_texts:
                seen_texts.add(r_txt.lower())
                cands.append(r_txt)

        groups.append(
            {
                "query": q,
                "candidates": cands[:group_size],  # index 0 is always POSITIVE
                "base_id": pos_bid,
                "source": pos["source"],
            }
        )

    rng.shuffle(groups)
    with out_path.open("w", encoding="utf-8") as f:
        for g in groups:
            f.write(json.dumps(g, ensure_ascii=False) + "\n")
    print(f"Saved {len(groups)} listwise groups (x{group_size} = {len(groups)*group_size} pairs) -> {out_path}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-train", default=str(IN_TRAIN))
    ap.add_argument("--in-val", default=str(IN_VAL))
    ap.add_argument("--out-train", default=str(OUT_TRAIN))
    ap.add_argument("--out-val", default=str(OUT_VAL))
    args = ap.parse_args()

    mets = load_recon3d(RECON_PATH)
    met_by_id = {m.base_id: m for m in mets}

    # (base_id, text with informative BiGG ID, plain name) — see decoy_col in convert_split
    all_recon_texts = [(m.base_id, format_candidate_text(m), m.clean_name or m.name) for m in mets]
    # Short acronym Recon3D names (<= 8 chars clean_name) that previously caused shortcut bias
    short_acronyms = [
        (m.base_id, format_candidate_text(m), m.clean_name or m.name)
        for m in mets
        if 2 <= len(m.clean_name) <= 8
    ]
    print(f"Loaded {len(mets)} Recon3D mets ({len(short_acronyms)} short-acronym decoys).")

    convert_split(Path(args.in_train), Path(args.out_train), met_by_id, short_acronyms, all_recon_texts, group_size=8, seed=42)
    convert_split(Path(args.in_val), Path(args.out_val), met_by_id, short_acronyms, all_recon_texts, group_size=8, seed=43)


if __name__ == "__main__":
    main()
