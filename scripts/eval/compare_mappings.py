"""Compare reconcile.py with ready-made name -> Recon3D mappings (test_compare/*.json).

The mappings are plain dictionaries {name: "<BiGG id>_<compartment>"}; a name is looked up as written,
ignoring case. Compartments are dropped and old ids ("trp_L_c") are read as current ones ("trp__L").
The hmdb/kegg/cheBl/pubChem files map database ids, not names, so they cannot be asked for a name.

  python scripts/eval/compare_mappings.py names breastcancer_test.csv   # per name -> results/compare_<file>.csv
  python scripts/eval/compare_mappings.py labels --sets set1            # against the labelled real sets
"""

from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import argparse
import csv
import json
import re

from plain_to_recon.input_filter import repair_symbols
from plain_to_recon.recon_loader import load_recon3d
from plain_to_recon.review_policy import NOT_EXACT
from reconcile import Reconciler
from scripts.eval.score_real import SETS, load

MAPPINGS = {"synonym": "new-synonym-mapping.json", "toy": "toy-mapping.json", "refmet": "refmet_recon3d.json"}


def load_mappings(ids: set[str]) -> dict[str, dict[str, str]]:
    def base(v: str) -> str:
        v = re.sub(r"_[a-z]$", "", v)
        new = re.sub(r"_([LDRSB])(?=$|_)", r"__\1", v)
        return v if v in ids or new not in ids else new

    out = {}
    for name, file in MAPPINGS.items():
        d = json.loads((ROOT / "test_compare" / file).read_text(encoding="utf-8"))
        out[name] = {k.lower().strip(): base(v) for k, v in d.items()}
    return out


def ask(mapping: dict[str, str], name: str) -> str | None:
    return mapping.get(name.lower().strip()) or mapping.get(repair_symbols(name).lower().strip())


def by_name(path: Path, rec: Reconciler, maps: dict[str, dict[str, str]]) -> None:
    with path.open(encoding="utf-8-sig", newline="") as f:
        names = [r[0] for r in csv.reader(f) if r][1:]
    out = ROOT / "results" / f"compare_{path.stem}.csv"
    res = rec.match(names, review=True)
    res = [replace(r, status="UNMATCHED", base_id=None, recon_name=None) if r.status in NOT_EXACT else r for r in res]  # no exact match
    counts = {m: {"found": 0, "same_auto": 0, "other_auto": 0, "same_review": 0, "other_review": 0, "we_unmatched": 0} for m in maps}
    with out.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["input", "status", "ours", "ours_name", *maps, "agreement"])
        for n, r in zip(names, res):
            theirs = {m: ask(d, n) for m, d in maps.items()}
            for m, t in theirs.items():
                if t:
                    c = counts[m]
                    c["found"] += 1
                    key = "we_unmatched" if r.status == "UNMATCHED" else ("same_" if t == r.base_id else "other_") + r.status.lower()
                    c[key] += 1
            given = {t for t in theirs.values() if t}
            verdict = ("none" if not given and not r.base_id else "only_ours" if not given else "only_theirs" if not r.base_id
                       else "same" if given == {r.base_id} else "different" if r.base_id not in given else "partly")
            w.writerow([n, r.status, r.base_id or "", r.recon_name or "", *(t or "" for t in theirs.values()), verdict])
    print(f"{len(names)} names; ours:", {s: sum(r.status == s for r in res) for s in ("AUTO", "REVIEW", "UNMATCHED")})
    for m, c in counts.items():
        print(f"{m:8s}", c)
    print("only ours (AUTO, in no mapping):", sum(r.status == "AUTO" and not any(ask(d, n) for d in maps.values()) for n, r in zip(names, res)))
    print(f"Saved -> {out.relative_to(ROOT)}")


def by_label(sets: list[str], rec: Reconciler, maps: dict[str, dict[str, str]]) -> None:
    """Coverage and accuracy on names whose submitter gave a database id that leads to Recon3D."""
    print(f"{'set':8s} {'method':12s} {'n':>5} {'given%':>7} {'right%':>7} {'wrong':>5}")
    for s in sets:
        path = SETS.get(s, ROOT / "data" / "real_fresh.csv")
        rows = [r for r in load(path) if r["label_status"] == "in_recon"]
        names = [r["query"] for r in rows]
        accepted = [set(r["accepted_base_ids"].split("|")) for r in rows]
        answers = {"ours AUTO": [r.base_id if r.status == "AUTO" else None for r in rec.match(names, review=True)]}
        answers |= {m: [ask(d, n) for n in names] for m, d in maps.items()}
        for m, a in answers.items():
            given = [(x, ok, n) for x, ok, n in zip(a, accepted, names) if x]
            wrong = [g for g in given if g[0] not in g[1]]
            print(f"{s:8s} {m:12s} {len(names):5d} {100 * len(given) / len(names):7.1f} {100 * (1 - len(wrong) / max(1, len(given))):7.1f} {len(wrong):5d}"
                  + "   e.g. " + "; ".join(f"{n[:28]} -> {x}" for x, _, n in wrong[:4]))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="mode", required=True)
    sub.add_parser("names").add_argument("file", type=Path)
    sub.add_parser("labels").add_argument("--sets", nargs="+", choices=[*SETS, "fresh"], default=[*SETS, "fresh"])
    args = ap.parse_args()
    maps = load_mappings({m.base_id for m in load_recon3d(ROOT / "data" / "Recon3D.json")})
    rec = Reconciler(curation=False, recon="bigg")
    if args.mode == "names":
        by_name(args.file, rec, maps)
    else:
        by_label(args.sets, rec, maps)


if __name__ == "__main__":
    main()
