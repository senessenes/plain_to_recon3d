"""Check of the lipid rules (plain_to_recon/lipid_rules.py), each with the step on and off:

  atlas     agreement with the Claude map of the tumor atlas names (data/external/compare_methods/inputs/claude_map.csv
            and the relation same / class / none in metabolite_map.json; both stay out of git) and the score
            against the answer key
  labelled  the eight sets of eval_versions.py (run that with --dict v5 first): exact matches must not get worse

  .venv/bin/python scripts/eval/check_lipids.py atlas
  .venv/bin/python scripts/eval/check_lipids.py labelled
"""

from __future__ import annotations

import csv
import json
import random
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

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
    """Results with and without the step. A name without a lipid takes the same path in both, so it runs once."""
    on, rules = rec.match(names, review=review), rec.lipids
    touched = [i for i, n in enumerate(names) if any(rules.find(p) for p in (rec._parts(n) or [n]))]
    rec.lipids = None
    off = list(on)
    for i, r in zip(touched, rec.match([names[i] for i in touched], review=review)):
        off[i] = r
    rec.lipids = rules
    print(f"{len(touched)} of {len(names)} names hold a lipid that the rules read")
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
    print("  changed by the step:", dict(diff))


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
        print(f"  step {label}: {len(got)} names matched; of the {len(key)} names in the answer key {given} got an answer, "
              f"right {strict} ({strict / given:.1%}), with double entries {wide} ({wide / given:.1%})")


def labelled(rec: Reconciler) -> None:
    """Names with a lipid are matched again with the step on and off; the other names keep the stored answers of
    eval_versions.py (v5), which a random sample of them confirms."""
    stored = [r for name in ALL_SETS for r in read("v5", name)]
    parts = {r["query"]: rec._parts(r["query"]) or [r["query"]] for r in stored}
    lipids = [n for n in parts if any(rec.lipids.find(p) for p in parts[n])]
    others = random.Random(0).sample([n for n in parts if n not in set(lipids)], 300)
    accepted = {r["query"]: r["accepted"] for r in stored}
    new = {}
    for review in (False, True):
        print("--review" if review else "default")
        on, off = both(rec, lipids, review)
        new[review] = {n: (x.status, x.base_id or "") for n, x in zip(lipids, on)}
        changes(lipids, on, off, accepted)
        st, bid = ("status", "base_id") if review else ("full_status", "full_base_id")
        was = {r["query"]: (r[st], r[bid]) for r in stored}
        print("  stored answers confirmed:", sum((x.status, x.base_id or "") == was[n] for n, x in zip(lipids, off)), "of", len(lipids),
              "lipids (step off),", sum((x.status, x.base_id or "") == was[n] for n, x in zip(others, rec.match(others, review=review))), "of", len(others), "others")
    for label in ("off", "on"):
        rows = stored if label == "off" else [
            {**r, "status": new[True][q][0], "base_id": new[True][q][1], "full_status": new[False][q][0], "full_base_id": new[False][q][1]}
            if (q := r["query"]) in new[True] else r for r in stored]
        for view in ("no-review", "AUTO"):
            c = counts(rows, VIEWS[view])
            print(f"step {label:3s} {view:9s} {c['n']} labelled names: matched {c['given']} ({c['given'] / c['n']:.1%}), right "
                  f"{c['right'] / c['given']:.1%}, wrong {c['given'] - c['right']} | without a label {c['out_given']} of {c['out_n']} matched")
        print(f"step {label:3s} class only:", Counter(r["label_status"] for r in rows if r["full_status"] == "CLASS_ONLY"))


if __name__ == "__main__":
    reconciler = Reconciler(curation=False)
    for r in (reconciler, reconciler.bigg):
        remember_scores(r)
    {"atlas": atlas, "labelled": labelled}[sys.argv[1]](reconciler)
