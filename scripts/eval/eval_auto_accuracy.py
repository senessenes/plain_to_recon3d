"""How often is an AUTO match right? Old rule (probability only) against the name check.

Runs Reconciler.match on the three real sets and counts every AUTO decision:
  * in-Recon names: right if the match is one of the metabolites the submitter's id maps to
  * out-of-Recon names: AUTO although no Recon3D metabolite carries the submitter's id. These are
    either wrong matches or gaps in Recon3D's annotations, so they are listed for inspection
    instead of being counted as errors.
Regimes: `on` = as shipped; `holdout` = the tested names are removed from both ChEBI dictionaries,
i.e. every name is one the dictionaries have never seen (worst case).

Ground truth and dictionary both rely on ChEBI ids, so `on` is somewhat optimistic for names
that submitters copied from ChEBI.

  .venv/bin/python scripts/data/build_fresh_testset.py      # once
  .venv/bin/python scripts/eval/eval_auto_accuracy.py
The parts are independent; run them side by side with e.g. --sets fresh --regimes on.
Outputs: results/auto_accuracy_<tag>.json and data/real/auto_check_<tag>.csv (every AUTO to inspect)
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

from plain_to_recon.chem_normalizer import normalize_text
from plain_to_recon.name_evidence import NameEvidence, load_synonyms
from plain_to_recon.prefilter import ReconPrefilter
from plain_to_recon.query_rules import split_candidate_list
from plain_to_recon.stage1_hybrid import DEFAULT_SYNONYMS
from reconcile import SYNONYMS_V2, SYNONYMS_V3, Reconciler
from scripts.eval.score_real import SETS, load

FRESH = ROOT / "data" / "real_fresh.csv"


def main() -> None:
    ap = argparse.ArgumentParser(description="AUTO accuracy with and without the name check.")
    ap.add_argument("--sets", nargs="+", choices=[*SETS, "fresh"], default=[*SETS, "fresh"])
    ap.add_argument("--regimes", nargs="+", choices=["on", "holdout"], default=["on", "holdout"])
    ap.add_argument("--dictionary", choices=["v1", "v2", "v3"], default="v3")
    args = ap.parse_args()
    rec = Reconciler(curation=False, recon="bigg", synonyms_path=SYNONYMS_V3)  # v4 only adds codes and Recon3D names, which cannot be held out
    syns = load_synonyms({"v1": DEFAULT_SYNONYMS, "v2": SYNONYMS_V2, "v3": SYNONYMS_V3}[args.dictionary])
    model_score = rec.score
    sets = {k: load(p) for k, p in SETS.items() if k in args.sets}
    if "fresh" in args.sets:
        with FRESH.open("r", encoding="utf-8") as f:
            sets["fresh"] = list(csv.DictReader(f))
    report, inspect = [], []
    print(f"{'set/regime':17s} {'rule':12s} {'n':>5} {'AUTO%':>6} {'AUTO ok':>8} {'wrong':>5} {'REVIEW%':>7} {'UNM%':>5} | {'out n':>5} {'out→AUTO%':>9}")
    for set_name, rows in sets.items():
        names = [r["query"] for r in rows]
        banned = {normalize_text(n) for n in names}
        for regime in args.regimes:
            hold = regime == "holdout"
            use = {b: [n for n in ns if normalize_text(n) not in banned] for b, ns in syns.items()} if hold else syns
            rec.retriever.sparse = ReconPrefilter(rec.metabolites, extra_synonyms=use)
            check = NameEvidence(rec.metabolites, use, ignore_names=set(names) if hold else None)
            output = model_score([p for n in names for p in (split_candidate_list(n) or [n])])
            rec.score = lambda _flat, output=output: output  # both rules judge the same model output
            for rule, ev in (("probability", None), ("name check", check)):
                rec.evidence = ev
                res = rec.match(names, review=True)
                inr = [(r, m) for r, m in zip(rows, res) if r["label_status"] == "in_recon"]
                out = [(r, m) for r, m in zip(rows, res) if r["label_status"] != "in_recon"]
                auto = [(r, m) for r, m in inr if m.status == "AUTO"]
                wrong = [(r, m) for r, m in auto if m.base_id not in r["accepted_base_ids"].split("|")]
                out_auto = [(r, m) for r, m in out if m.status == "AUTO"]
                n = len(inr)
                s = {
                    "set": set_name, "regime": regime, "rule": rule, "n": n, "auto": len(auto), "auto_wrong": len(wrong),
                    "auto_precision": 1 - len(wrong) / max(1, len(auto)),
                    "review": sum(m.status == "REVIEW" for _, m in inr),
                    "unmatched": sum(m.status == "UNMATCHED" for _, m in inr),
                    "out_n": len(out), "out_auto": len(out_auto),
                }
                report.append(s)
                print(f"{set_name + '/' + regime:17s} {rule:12s} {n:5d} {100 * len(auto) / n:6.1f} {100 * s['auto_precision']:7.1f}% "
                      f"{len(wrong):5d} {100 * s['review'] / n:7.1f} {100 * s['unmatched'] / n:5.1f} | {len(out):5d} {100 * len(out_auto) / max(1, len(out)):8.1f}", flush=True)
                for kind, sel in (("wrong_id", wrong), ("no_recon_id", out_auto)):
                    for r, m in sel:
                        acc = r["accepted_base_ids"]
                        inspect.append([set_name, regime, rule, kind, r["query"], m.base_id, m.recon_name, f"{m.probability:.3f}",
                                        m.source, acc, "; ".join(rec.met_by_id[a].name for a in acc.split("|") if a in rec.met_by_id),
                                        r["database_identifier"]])
    tag = "-".join([*args.sets, *args.regimes])
    out_csv = ROOT / "data" / "real" / f"auto_check_{tag}.csv"
    with out_csv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["set", "regime", "rule", "kind", "query", "base_id", "recon_name", "probability", "source",
                    "label_ids", "label_names", "database_identifier"])
        w.writerows(inspect)
    out_json = ROOT / "results" / f"auto_accuracy_{tag}.json"
    out_json.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"Saved -> {out_json.relative_to(ROOT)}, {out_csv.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
