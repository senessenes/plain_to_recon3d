"""Third real test set: names no rule, threshold or error analysis has looked at.

Built offline from the MetaboLights rows already collected (build_real_testset.py):
  * in-Recon names: parts of "A;B;C" / "A|B|C" cells whose identifier column has the same number of
    parts, so every name has its own ChEBI/HMDB id. These cells were excluded from the other sets.
  * out-of-Recon names: id_not_in_recon names left out of the 1,000-name samples of score_real.py.
Names already present in data/real_test.csv or data/real_holdout.csv (in-Recon side) are dropped.

  .venv/bin/python scripts/data/build_fresh_testset.py      -> data/real_fresh.csv
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import csv
import random
import re
from collections import defaultdict

from plain_to_recon.chem_normalizer import normalize_text
from plain_to_recon.recon_loader import load_recon3d
from scripts.eval.score_real import SETS, load

RAW = [ROOT / "data" / "real" / f for f in ("metabolights_maf_rows.csv", "metabolights_maf_rows_holdout.csv")]
OUT_CSV = ROOT / "data" / "real_fresh.csv"
N_OUT = 2000
SEED = 21
FIELDS = ["query", "accepted_base_ids", "label_source", "database_identifier", "label_status", "n_studies", "studies"]
_ID_RE = re.compile(r"^(?:CHEBI:\s*(\d+)|HMDB0*(\d+))$", re.IGNORECASE)


def main() -> None:
    by_id: dict[tuple[str, str], set[str]] = defaultdict(set)
    for m in load_recon3d(ROOT / "data" / "Recon3D.json"):
        for db in ("chebi", "hmdb"):
            for x in m.annotations.get(db, []):
                mm = _ID_RE.match(x if ":" in x or db == "hmdb" else f"CHEBI:{x}")
                if mm:
                    by_id[(db, mm.group(1) or mm.group(2))].add(m.base_id)

    seen: set[str] = set()
    unsampled: list[dict] = []
    for path in SETS.values():
        with path.open("r", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        seen |= {normalize_text(r["query"]) for r in rows}
        used = {r["query"] for r in load(path)}
        unsampled += [r for r in rows if r["label_status"] == "id_not_in_recon" and r["query"] not in used
                      and not re.search(r"[;|]", r["query"])]

    groups: dict[str, dict] = {}
    for path in RAW:
        with path.open("r", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                for sep in ";|":
                    names = [x.strip() for x in r["name"].split(sep)]
                    ids = [x.strip() for x in r["database_identifier"].split(sep)]
                    if len(names) < 2 or len(names) != len(ids):
                        continue
                    for name, dbid in zip(names, ids):
                        mm = _ID_RE.match(dbid)
                        key = normalize_text(name)
                        if not mm or len(name) < 3 or not key or key in seen:
                            continue
                        db = "chebi" if mm.group(1) else "hmdb"
                        targets = by_id.get((db, mm.group(1) or mm.group(2)))
                        if not targets:
                            continue
                        g = groups.setdefault(key, {"query": name, "t": set(), "src": set(), "id": set(), "st": set()})
                        g["t"] |= targets
                        g["src"].add(db)
                        g["id"].add(dbid)
                        g["st"].add(r["study"])

    rows_out = [
        {"query": g["query"], "accepted_base_ids": "|".join(sorted(g["t"])), "label_source": "+".join(sorted(g["src"])),
         "database_identifier": "|".join(sorted(g["id"])), "label_status": "in_recon",
         "n_studies": len(g["st"]), "studies": "|".join(sorted(g["st"]))[:200]}
        for g in groups.values()
    ]
    rows_out.sort(key=lambda r: r["query"].lower())
    random.Random(SEED).shuffle(unsampled)
    keep: dict[str, dict] = {}
    for r in unsampled:
        keep.setdefault(normalize_text(r["query"]), r)
        if len(keep) == N_OUT:
            break
    with OUT_CSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows_out)
        w.writerows(keep.values())
    print(f"{len(rows_out)} in-Recon names, {len(keep)} out-of-Recon names -> {OUT_CSV.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
