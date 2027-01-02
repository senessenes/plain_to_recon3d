"""Check of the lipid rules (lipid_rules.py) and the formula check (name_formula.py), with both steps on and both off:

  atlas     agreement with the Claude map of the tumor atlas names (data/external/compare_methods/inputs/claude_map.csv
            and the relation same / class / none in metabolite_map.json; both stay out of git) and the score
            against the answer key
  labelled  the eight sets of eval_versions.py (run that with --dict v5 first: it writes the sets): exact matches must not get worse

  .venv/bin/python scripts/eval/check_lipids.py atlas
  .venv/bin/python scripts/eval/check_lipids.py labelled
"""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from plain_to_recon.review_policy import NOT_EXACT  # noqa: E402
from reconcile import Reconciler  # noqa: E402
from scripts.eval.eval_versions import ALL_SETS, VIEWS, counts, read  # noqa: E402

ATLAS = ROOT / "data" / "external" / "tumor_atlas"
CLAUDE_MAP = ROOT / "data" / "external" / "compare_methods" / "inputs" / "claude_map.csv"


def remember_scores(rec: Reconciler) -> None:
    """Score every name once: the runs below ask for the same names again and again."""
    score, known = rec.score, {}

    def cached(names):
        if new := [n for n in dict.fromkeys(names) if n not in known]:
            lists, p_none = score(new)
            known.update(zip(new, zip(lists, p_none)))
        return [known[n][0] for n in names], np.array([known[n][1] for n in names])
    rec.score = cached


def both(rec: Reconciler, names: list[str], review: bool = False):
    """Results with both steps on, and with both off (the version before them)."""
    on, kept = rec.match(names, review=review), (rec.lipids, rec.formulas)
    rec.lipids = rec.formulas = rec.bigg.formulas = None
    off = rec.match(names, review=review)
    rec.lipids, rec.formulas = kept
    rec.bigg.formulas = rec.formulas
    return on, off


def atlas_id(r) -> str:
    """Our id as the atlas writes it: "ala__L" -> "ala_L"."""
    return (r.base_id or "").replace("__", "_")


def changes(names, on, off, accepted=None) -> None:
    diff = Counter()
    for n, a, b in zip(names, on, off):
        if (a.status, a.base_id) != (b.status, b.base_id):
            diff[f"{b.status} -> {a.status}" + (" (other record)" if a.status == b.status else "")] += 1
            if b.base_id or a.status == "MATCHED":
                print("  ", repr(n[:90]), "|", b.status, b.base_id, "->", a.status, a.base_id, "|", "; ".join(a.review_reasons),
                      "" if accepted is None else f"| accepted {accepted.get(n) or '-'}")
    print("  changed by the steps:", dict(diff))


def atlas(rec: Reconciler) -> None:
    linked = {r["name"]: r["entry"] for r in csv.DictReader(CLAUDE_MAP.open(encoding="utf-8"))}
    relation = {n: v["recon"]["relation"] for n, v in json.loads((ATLAS / "metabolite_map.json").read_text())["metabolites"].items()}
    names = list(linked)
    on, off = both(rec, names)
    table = Counter((relation[n], r.status, "same record" if atlas_id(r) == linked[n] else "other") for n, r in zip(names, on))
    print("Claude map relation | our status | record")
    for k, v in sorted(table.items()):
        print(f"  {v:5d}", *k, sep="  ")
    ours = [r for r in on if r.status == "CLASS_ONLY"]
    print(f"  class links: {len(ours)} names, {len({r.base_id for r in ours})} class records")
    several = [n for n, r in zip(names, on) if r.status == "ONE_OF_SEVERAL"]
    print(f"  one of several lipids: {len(several)} names, {sum(atlas_id(r) == linked[r.query] for r in on if r.status == 'ONE_OF_SEVERAL')} with the record of the map")
    for n, r in zip(names, on):
        if (r.status == "CLASS_ONLY") != (relation[n] == "class") or (r.status == "CLASS_ONLY" and r.base_id != linked[n]):
            print("  differs:", repr(n), "| map:", relation[n], linked[n] or "-", "| ours:", r.status, r.base_id or "-")
    changes(names, on, off)
    key = {r["name"]: r for r in csv.DictReader((ATLAS / "known_links_answer_key.csv").open(encoding="utf-8")) if "econ" in r["model"]}
    for label, res in (("on", on), ("off", off)):
        got = {n: atlas_id(r) for n, r in zip(names, res) if r.status == "MATCHED"}
        strict = sum(got.get(n) == k["correct_entry"] for n, k in key.items())
        wide = sum(got.get(n) in {k["correct_entry"], *k["double_entries"].replace(";", " ").replace("|", " ").split()} for n, k in key.items())
        given = sum(n in got for n in key)
        print(f"  steps {label}: {len(got)} names matched; of the {len(key)} names in the answer key {given} got an answer, "
              f"right {strict} ({strict / given:.1%}), with double entries {wide} ({wide / given:.1%})")


def labelled(rec: Reconciler) -> None:
    """Every name of the eight sets is matched again (about six minutes on a GPU)."""
    stored = [r for name in ALL_SETS for r in read("v5", name)]
    names = list(dict.fromkeys(r["query"] for r in stored))
    accepted = {r["query"]: r["accepted"] for r in stored}
    answers = {}
    for review in (False, True):
        print("--review" if review else "default")
        on, off = both(rec, names, review)
        changes(names, on, off, accepted)
        answers[review] = {"on": dict(zip(names, on)), "off": dict(zip(names, off))}
    for label in ("off", "on"):
        full, auto = answers[False][label], answers[True][label]
        rows = [{**r, "status": auto[q].status, "base_id": auto[q].base_id or "", "full_status": full[q].status,
                 "full_base_id": full[q].base_id or ""} for r in stored for q in [r["query"]]]
        for view in ("no-review", "AUTO"):
            c = counts(rows, VIEWS[view])
            print(f"steps {label:3s} {view:9s} {c['n']} labelled names: matched {c['given']} ({c['given'] / c['n']:.1%}), right "
                  f"{c['right'] / c['given']:.1%}, wrong {c['given'] - c['right']} | without a label {c['out_given']} of {c['out_n']} matched")
        for status in NOT_EXACT:
            sub = [r for r in rows if r["full_status"] == status]
            print(f"steps {label:3s} {status}:", dict(Counter(r["label_status"] for r in sub)), "| label = this record:", sum(r["full_base_id"] in r["accepted"].split("|") for r in sub))


if __name__ == "__main__":
    reconciler = Reconciler(curation=False)
    for r in (reconciler, reconciler.bigg):
        remember_scores(r)
    {"atlas": atlas, "labelled": labelled}[sys.argv[1]](reconciler)
