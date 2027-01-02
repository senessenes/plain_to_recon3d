"""Score every real-set name once and save per-name outputs for threshold analysis.

For each real set (data/real_test.csv, data/real_holdout.csv) and ChEBI regime (on / holdout)
writes data/real/scored_<set>_<regime>.csv with the top candidates, their probabilities and
P(none). Names in "A;B;C" candidate-list format are left out (not single names); a random sample
of id_not_in_recon names is kept for the false-match side.

  .venv/bin/python scripts/eval/score_real.py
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
from pathlib import Path

from plain_to_recon.chem_normalizer import normalize_text
from scripts.eval.eval_real import category
from plain_to_recon.prefilter import ReconPrefilter
from reconcile import Reconciler

SETS = {"set1": ROOT / "data" / "real_test.csv", "holdout": ROOT / "data" / "real_holdout.csv"}
N_OUT = 1000
SEED = 3


def load(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8") as f:
        rows = [r for r in csv.DictReader(f) if category(r["query"]) != "multi_candidate"]
    inr = [r for r in rows if r["label_status"] == "in_recon"]
    out = [r for r in rows if r["label_status"] != "in_recon"]
    random.Random(SEED).shuffle(out)
    return inr + out[:N_OUT]


def main() -> None:
    rec = Reconciler(recon="bigg")
    chebi = json.loads((ROOT / "data" / "recon3d_chebi_synonyms.json").read_text(encoding="utf-8"))
    for set_name, path in SETS.items():
        rows = load(path)
        banned = {normalize_text(r["query"]) for r in rows}
        holdout = {b: kept for b, ns in chebi.items() if (kept := [n for n in ns if normalize_text(n) not in banned])}
        for regime, syns in (("on", chebi), ("holdout", holdout)):
            rec.retriever.sparse = ReconPrefilter(rec.metabolites, extra_synonyms=syns)
            lists, p_none = rec.score([r["query"] for r in rows])
            out_path = ROOT / "data" / "real" / f"scored_{set_name}_{regime}.csv"
            with out_path.open("w", encoding="utf-8", newline="") as f:
                w = csv.writer(f)
                w.writerow(["query", "label_status", "accepted", "category", "p_none"]
                           + [f"{k}{i}" for i in (1, 2, 3) for k in ("id", "p")])
                for r, cl, pn in zip(rows, lists, p_none):
                    top = (cl + [("", 0.0)] * 3)[:3]
                    w.writerow([r["query"], r["label_status"], r["accepted_base_ids"], category(r["query"]), f"{pn:.5f}"]
                               + [x for b, p in top for x in (b, f"{p:.5f}")])
            print(f"{set_name}/{regime}: {len(rows)} names -> {out_path.relative_to(ROOT)}", flush=True)


if __name__ == "__main__":
    main()
