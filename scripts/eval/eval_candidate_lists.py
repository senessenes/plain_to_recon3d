"""Candidate-list cells ("A;B;C") from the real MetaboLights sets: whole-string vs part-by-part.

Label: the Recon3D metabolites of the identifiers the submitter gave for the cell (any of them is
a consistent answer). Cells whose identifiers map to no Recon3D metabolite are sampled to see how
often a proposal is made anyway.

  .venv/bin/python scripts/eval/eval_candidate_lists.py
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
import time
from pathlib import Path

from plain_to_recon.query_rules import split_candidate_list
from plain_to_recon.review_policy import NOT_EXACT
from reconcile import Reconciler

SETS = [ROOT / "data" / "real_test.csv", ROOT / "data" / "real_holdout.csv"]
N_OUT = 300


def main() -> None:
    inr, out = [], []
    for path in SETS:
        with path.open("r", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                if split_candidate_list(r["query"]):
                    (inr if r["label_status"] == "in_recon" else out).append(r)
    random.Random(5).shuffle(out)
    out = out[:N_OUT]
    rows = inr + out
    names = [r["query"] for r in rows]

    rec = Reconciler(curation=False, recon="bigg")
    tau = rec.tau["greedy"]
    t0 = time.perf_counter()
    whole, _ = rec.score(names)  # before: the cell scored as one name
    after = rec.match(names, review=True)
    print(f"{len(inr)} in-Recon list cells, {len(out)} sampled out-of-Recon list cells; {time.perf_counter() - t0:.0f}s")

    def summarize(idx: list[int]) -> dict:
        n = len(idx)
        acc = {i: set(rows[i]["accepted_base_ids"].split("|")) - {""} for i in idx}
        b_prop = [i for i in idx if whole[i] and whole[i][0][1] >= tau]
        a_prop = [i for i in idx if after[i].base_id and after[i].status not in NOT_EXACT]
        res = {
            "n": n,
            "before_proposal_rate": len(b_prop) / n,
            "before_proposal_consistent": sum(whole[i][0][0] in acc[i] for i in b_prop) / max(1, len(b_prop)),
            "before_any_label_in_top1": sum(bool(whole[i]) and whole[i][0][0] in acc[i] for i in idx) / n,
            "after_proposal_rate": len(a_prop) / n,
            "after_proposal_consistent": sum(after[i].base_id in acc[i] for i in a_prop) / max(1, len(a_prop)),
            "after_label_among_hits": sum(bool({a.base_id for a in after[i].alternatives} & acc[i]) for i in idx) / n,
            "after_mean_hits": sum(len(after[i].alternatives) for i in idx) / n,
            "after_status": {s: sum(after[i].status == s for i in idx) / n for s in ("AUTO", "REVIEW", *NOT_EXACT, "UNMATCHED")},
        }
        return res

    res = {"in_recon": summarize(list(range(len(inr)))), "id_not_in_recon": summarize(list(range(len(inr), len(rows))))}
    a, b = res["in_recon"], res["id_not_in_recon"]
    print(f"\nIN-RECON list cells (n={a['n']}):")
    print(f"  before (whole string): proposal {100*a['before_proposal_rate']:.1f}%, of which consistent with label {100*a['before_proposal_consistent']:.1f}%")
    print(f"  after  (part by part): proposal {100*a['after_proposal_rate']:.1f}%, of which consistent {100*a['after_proposal_consistent']:.1f}%; "
          f"a label metabolite among the listed hits {100*a['after_label_among_hits']:.1f}%; mean hits per cell {a['after_mean_hits']:.2f}")
    print(f"  after status: {', '.join(f'{k} {100*v:.1f}%' for k, v in a['after_status'].items())}")
    print(f"\nOUT-OF-RECON list cells (n={b['n']}): proposal before {100*b['before_proposal_rate']:.1f}% -> after {100*b['after_proposal_rate']:.1f}% "
          f"(all as REVIEW); mean hits {b['after_mean_hits']:.2f}")
    path = ROOT / "results" / f"eval_candidate_lists_{time.strftime('%Y%m%d_%H%M%S')}.json"
    path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"Saved -> {path}")


if __name__ == "__main__":
    main()
