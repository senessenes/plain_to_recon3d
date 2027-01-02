"""Metabolitics' name mapping on its own, compared with reconcile.py on the same names.

This is the 'metabolite-name-mapping' step of the Metabolitics starters guide without the rest of the
pipeline (fold change, flux analysis, classifier). It follows utils/io_utils.load_metabolite_mapping
and sklearn_utils.FeatureRenaming:

  1. local:  the lower-cased name is looked up in new-synonym-mapping.json as it stands
  2. RefMet: names not found are sent to the RefMet service (metabolomicsworkbench.org); the standard
             name that comes back is looked up in refmet_recon3d.json

Unlike the original, the dictionary file is not rewritten with what RefMet returned. RefMet's answers
are kept in results/refmet_answers.json, so a second run needs no network.

  python scripts/eval/compare_metabolitics.py names breastcancer_test.csv
  python scripts/eval/compare_metabolitics.py labels [--sets set1 holdout fresh]
  python scripts/eval/compare_metabolitics.py versions     # the eight sets of eval_versions.py, against its saved results
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import argparse
import csv
import io
import json
import re
import urllib.parse
import urllib.request

from plain_to_recon.review_policy import NOT_EXACT
from reconcile import Reconciler
from scripts.eval.score_real import SETS, load

FILES = ROOT / "test_compare"
CACHE = ROOT / "results" / "refmet_answers.json"
REFMET_URL = "https://www.metabolomicsworkbench.org/databases/refmet/name_to_refmet_new_min.php"
CHUNK = 200


def ask_refmet(names: list[str]) -> dict[str, str]:
    """{name: RefMet standard name, "-" if RefMet does not know it}."""
    known = json.loads(CACHE.read_text(encoding="utf-8")) if CACHE.exists() else {}
    todo = [n for n in dict.fromkeys(names) if n not in known]
    for i in range(0, len(todo), CHUNK):
        part = todo[i:i + CHUNK]
        data = urllib.parse.urlencode({"metabolite_name": "".join(n + "\n" for n in part)}).encode()
        with urllib.request.urlopen(REFMET_URL, data=data, timeout=120) as resp:
            lines = resp.read().decode("utf-8", errors="replace").split("\n")[1:]
        got = {c[0]: c[1] for c in (line.split("\t") for line in lines) if len(c) > 1}
        if not got:
            raise SystemExit("RefMet returned nothing usable; no result was saved for this part")
        known.update({n: got.get(n, "-") for n in part})
        CACHE.write_text(json.dumps(known, ensure_ascii=False, indent=1, sort_keys=True), encoding="utf-8")
    return {n: known[n] for n in names}


def metabolitics(names: list[str]) -> list[tuple[str | None, str]]:
    """(BiGG id with compartment or None, "local" | "refmet" | "") per name."""
    local = json.loads((FILES / "new-synonym-mapping.json").read_text(encoding="utf-8"))
    refmet = json.loads((FILES / "refmet_recon3d.json").read_text(encoding="utf-8"))
    low = [n.lower() for n in names]
    standard = ask_refmet([n for n in low if n not in local])
    return [(local[n], "local") if n in local else (refmet[standard[n]], "refmet") if standard[n] in refmet else (None, "")
            for n in low]


def base(v: str | None) -> str | None:
    return re.sub(r"_[a-z]$", "", v) if v else None


def read_names(path: Path) -> list[str]:
    """Names below (or, in a ";" table, right of) the header. When a header row is turned into a column,
    the commas inside names become line breaks ("2<newline>3-Dihydroxybutanoic acid"): these are put back."""
    text = path.read_text(encoding="utf-8-sig").strip("\n")
    if ";" in text.split("\n", 1)[0]:
        fields = text.split(";")
    else:
        fields = [r[0] for r in csv.reader(io.StringIO(text, newline="")) if r]
    return [re.sub(r"\r?\n", ",", n) for n in fields[1:]]


def by_name(path: Path, rec: Reconciler) -> None:
    names = read_names(path)
    theirs, ours = metabolitics(names), rec.match(names, review=True)
    out = ROOT / "results" / f"compare_metabolitics_{path.stem}.csv"
    with out.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["input", "metabolitics", "metabolitics_name", "metabolitics_step", "ours", "ours_name", "ours_status"])
        for n, (t, step), o in zip(names, theirs, ours):
            t = base(t)
            w.writerow([n, t or "", rec.met_by_id[t].name if t else "", step, o.base_id or "", o.recon_name or "", o.status])
    steps = [s for _, s in theirs]
    print(f"\n{path.name}: {len(names)} names | Metabolitics: {steps.count('local')} local + {steps.count('refmet')} RefMet = {sum(map(bool, steps))}")
    print("ours:", {s: sum(o.status == s for o in ours) for s in ("AUTO", "REVIEW", *NOT_EXACT, "UNMATCHED")})
    print(f"Saved -> {out.relative_to(ROOT)}")


def by_label(sets: list[str]) -> None:
    rec = Reconciler(curation=False, recon="bigg")
    report = []
    for s in sets:
        rows = [r for r in load(SETS.get(s, ROOT / "data" / "real_fresh.csv")) if r["label_status"] == "in_recon"]
        names = [r["query"] for r in rows]
        theirs = metabolitics(names)
        ours = rec.match(names, review=True)
        answers = {
            "Metabolitics local": [base(t) if step == "local" else None for t, step in theirs],
            "Metabolitics RefMet": [base(t) if step == "refmet" else None for t, step in theirs],
            "Metabolitics all": [base(t) for t, _ in theirs],
            "ours AUTO": [o.base_id if o.status == "AUTO" else None for o in ours],
            "ours AUTO+REVIEW": [o.base_id if o.status not in NOT_EXACT else None for o in ours],
        }
        for m, a in answers.items():
            given = [(x, r) for x, r in zip(a, rows) if x]
            wrong = [(r["query"], x, r["accepted_base_ids"]) for x, r in given if x not in r["accepted_base_ids"].split("|")]
            report.append({"set": s, "method": m, "n": len(rows), "given": len(given), "wrong": len(wrong), "wrong_names": wrong})
            print(f"{s:8s} {m:20s} n={len(rows):5d} given={len(given):5d} ({100 * len(given) / len(rows):.1f}%) "
                  f"agree={100 * (1 - len(wrong) / max(1, len(given))):.1f}% wrong={len(wrong)}", flush=True)
    out = ROOT / "results" / f"compare_metabolitics_labels_{'-'.join(sets)}.json"
    out.write_text(json.dumps(report, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"Saved -> {out.relative_to(ROOT)}")


def by_version(tag: str = "v4") -> None:
    """Metabolitics on the names of eval_versions.py (run that first); both are judged by the same labels."""
    from scripts.eval.eval_versions import ALL_SETS, EXT, VIEWS, counts, read

    report = []
    for s in ALL_SETS:
        rows = read(tag, s)
        theirs = metabolitics([r["query"] for r in rows])
        with (EXT / f"metabolitics_{s}.csv").open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["query", "label_status", "accepted", "metabolitics", "step", "ours_status", "ours", "ours_no_review"])
            for r, (t, step) in zip(rows, theirs):
                r["m"], r["step"] = base(t) or "", step
                w.writerow([r["query"], r["label_status"], r["accepted"], r["m"], step, r["status"], r["base_id"], r["full_base_id"]])
        views = {"Metabolitics local": lambda r: r["m"] if r["step"] == "local" else "",
                 "Metabolitics RefMet": lambda r: r["m"] if r["step"] == "refmet" else "",
                 "Metabolitics all": lambda r: r["m"], **{f"ours {k}": v for k, v in VIEWS.items()}}
        for m, given in views.items():
            c = counts(rows, given)
            report.append({"set": s, "method": m, **c})
            print(f"{s:13s} {m:20s} matched {c['given']:5d}/{c['n']:<5d} {100 * c['given'] / c['n']:5.1f}%  right "
                  f"{100 * c['right'] / max(1, c['given']):5.1f}%  wrong {c['given'] - c['right']:3d} | no id: {c['out_given']}/{c['out_n']}", flush=True)
    (ROOT / "results" / "compare_metabolitics_versions.json").write_text(json.dumps(report, indent=1), encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="mode", required=True)
    sub.add_parser("names").add_argument("files", nargs="+", type=Path)
    sub.add_parser("labels").add_argument("--sets", nargs="+", choices=[*SETS, "fresh"], default=[*SETS, "fresh"])
    sub.add_parser("versions")
    args = ap.parse_args()
    if args.mode == "versions":
        by_version()
        return
    if args.mode == "labels":
        by_label(args.sets)
        return
    rec = Reconciler(curation=False, recon="bigg")
    for path in args.files:
        by_name(path, rec)


if __name__ == "__main__":
    main()
