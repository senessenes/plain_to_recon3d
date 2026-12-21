"""Extract a compact offline ChEBI synonym dictionary for Recon3D metabolites."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import gzip
import json
from collections import defaultdict
from pathlib import Path

from plain_to_recon.recon_loader import load_recon3d

DATA_DIR = ROOT / "data"
RECON_PATH = DATA_DIR / "Recon3D.json"
CHEBI_GZ = DATA_DIR / "chebi_names.tsv.gz"
OUT_JSON = DATA_DIR / "recon3d_chebi_synonyms.json"


def main() -> None:
    mets = load_recon3d(RECON_PATH)
    chebi_to_bases: dict[str, list[str]] = defaultdict(list)
    for m in mets:
        for cid in m.annotations.get("chebi", []):
            num = cid.replace("CHEBI:", "").strip()
            if num:
                chebi_to_bases[num].append(m.base_id)

    print(f"Recon3D references {len(chebi_to_bases)} unique ChEBI IDs across {len(mets)} base metabolites.")

    syns_by_base: dict[str, dict[str, None]] = defaultdict(dict)
    with gzip.open(CHEBI_GZ, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline()  # skip header
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            comp_id = parts[1].strip()
            if comp_id not in chebi_to_bases:
                continue
            lang = parts[6].strip().lower()
            if lang and lang != "en":
                continue
            ascii_name = parts[7].strip() or parts[2].strip()
            if len(ascii_name) < 2 or len(ascii_name) > 120:
                continue
            for bid in chebi_to_bases[comp_id]:
                syns_by_base[bid][ascii_name] = None

    out = {bid: list(names.keys()) for bid, names in syns_by_base.items()}
    with OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False)

    total_syns = sum(len(v) for v in out.values())
    size_kb = OUT_JSON.stat().st_size / 1024
    print(f"Saved {total_syns} ChEBI synonyms for {len(out)} Recon3D metabolites -> {OUT_JSON} ({size_kb:.1f} KB)")
    for sample_bid in ("glc__D", "orn", "taur", "thym", "sql"):
        if sample_bid in out:
            print(f"  {sample_bid}: {out[sample_bid][:6]}")


if __name__ == "__main__":
    main()
