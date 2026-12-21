"""Precision / coverage trade-off for a three-way output: AUTO / REVIEW / UNMATCHED.

Reads data/real/scored_<set>_<regime>.csv (score_real.py). A name is
  AUTO       if top-1 P >= t_auto and not flagged ambiguous,
  UNMATCHED  if top-1 P <  t_low (the current tau, 0.25),
  REVIEW     otherwise.
"Ambiguous" (optional): another top-3 candidate with P >= MIN_SIBLING_P is the same compound in
Recon3D (identical normalized name: duplicate entries) or its stereo partner (ids or names
differing only by D/L/R/S).

t_auto is chosen on set1 for each target precision and checked on the independent holdout set.

  .venv/bin/python scripts/eval/threshold_curve.py
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import csv
import json
import re
import time
from pathlib import Path

import numpy as np

from plain_to_recon.chem_normalizer import normalize_text
from plain_to_recon.recon_loader import load_recon3d
from reconcile import DEFAULT_CALIBRATOR
from plain_to_recon.review_policy import heavy_formula
from plain_to_recon.stage3_assigner import ListwiseNullCalibrator

REAL = ROOT / "data" / "real"
GRID = [round(x, 3) for x in np.concatenate([np.arange(0.25, 0.9, 0.05), np.arange(0.9, 1.0, 0.01), [0.995, 0.998, 0.999]])]
TARGETS = [0.98, 0.99, 0.995]
MIN_SIBLING_P = 0.01

_STEREO_TOKEN = re.compile(r"\b(?:d|l|dl|r|s|rs|[0-9]+[rs])\b")


def stereo_free(name: str) -> str:
    return re.sub(r"\s+", " ", _STEREO_TOKEN.sub(" ", normalize_text(name))).strip()


class SameCompound:
    def __init__(self) -> None:
        mets = load_recon3d(ROOT / "data" / "Recon3D.json")
        self.norm = {m.base_id: normalize_text(m.clean_name) for m in mets}
        self.nostereo = {m.base_id: stereo_free(m.clean_name) for m in mets}
        # formula without hydrogens: equal for duplicates, D/L pairs, positional isomers and charge forms
        self.heavy = {m.base_id: heavy_formula(m.formula) for m in mets}

    def same_formula(self, a: str, b: str) -> bool:
        return bool(a and b and a != b and self.heavy.get(a) and self.heavy.get(a) == self.heavy.get(b))

    def __call__(self, a: str, b: str) -> bool:
        if not a or not b or a == b:
            return False
        if re.sub(r"__[LDRS]$", "", a) == re.sub(r"__[LDRS]$", "", b):
            return True
        return self.norm.get(a) == self.norm.get(b) or (bool(self.nostereo.get(a)) and self.nostereo.get(a) == self.nostereo.get(b))


def load(set_name: str, regime: str, same: SameCompound) -> list[dict]:
    with (REAL / f"scored_{set_name}_{regime}.csv").open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        r["p1"] = float(r["p1"])
        acc = set(r["accepted"].split("|")) if r["accepted"] else set()
        r["in"] = r["label_status"] == "in_recon"
        r["ok"] = r["id1"] in acc
        r["top3_ok"] = any(r[f"id{i}"] in acc for i in (1, 2, 3))
        r["amb"] = any(same(r["id1"], r[f"id{i}"]) and float(r[f"p{i}"]) >= MIN_SIBLING_P for i in (2, 3))
        r["sib_p"] = max([float(r[f"p{i}"]) for i in (2, 3) if same.same_formula(r["id1"], r[f"id{i}"])] or [0.0])
    return rows


def stats(rows: list[dict], t_auto: float, t_low: float, use_amb: bool | float) -> dict:
    inr = [r for r in rows if r["in"]]
    out = [r for r in rows if not r["in"]]

    def status(r):
        if r["p1"] < t_low:
            return "UNMATCHED"
        flagged = (r["sib_p"] >= use_amb) if isinstance(use_amb, float) else (use_amb and r["amb"])
        if r["p1"] >= t_auto and not flagged:
            return "AUTO"
        return "REVIEW"

    st = [status(r) for r in inr]
    auto = [r for r, s in zip(inr, st) if s == "AUTO"]
    review = [r for r, s in zip(inr, st) if s == "REVIEW"]
    n = len(inr)
    return {
        "n": n,
        "auto_frac": len(auto) / n,
        "auto_precision": sum(r["ok"] for r in auto) / len(auto) if auto else 1.0,
        "auto_wrong_per_100": 100 * sum(not r["ok"] for r in auto) / n,
        "review_frac": len(review) / n,
        "review_top1_ok": sum(r["ok"] for r in review) / len(review) if review else 0.0,
        "review_top3_ok": sum(r["top3_ok"] for r in review) / len(review) if review else 0.0,
        "unmatched_frac": 1 - (len(auto) + len(review)) / n,
        "out_n": len(out),
        "out_auto_frac": sum(status(r) == "AUTO" for r in out) / len(out) if out else 0.0,
        "out_review_frac": sum(status(r) == "REVIEW" for r in out) / len(out) if out else 0.0,
    }


def main() -> None:
    _, meta = ListwiseNullCalibrator.load(DEFAULT_CALIBRATOR)
    t_low = float(meta["tau"]["greedy"])
    same = SameCompound()
    data = {(s, g): load(s, g, same) for s in ("set1", "holdout") for g in ("on", "holdout")}
    report: dict = {"created": time.strftime("%Y-%m-%d %H:%M:%S"), "t_low": t_low, "curves": {}, "selection": []}

    for use_amb in (False, True, 0.01, 0.03, 0.1):
        tag = (f"same_formula_sibling_p>={use_amb}" if isinstance(use_amb, float)
               else "with_name_ambiguity_rule" if use_amb else "threshold_only")
        report["curves"][tag] = {
            f"{s}/{g}": [{"t_auto": t, **stats(rows, t, t_low, use_amb)} for t in GRID] for (s, g), rows in data.items()
        }
        print(f"\n################ {tag} (UNMATCHED below {t_low:.2f})")
        print("Selected on set1 (ChEBI on + holdout regimes pooled), checked on the independent holdout set")
        hdr = f"{'target':>7} {'t_auto':>7} | {'set':14s} {'AUTO%':>6} {'AUTO prec':>9} {'wrong/100':>9} {'REVIEW%':>7} {'rev top3 ok':>11} {'UNM%':>5} {'out→AUTO%':>9}"
        print(hdr)
        pooled = data[("set1", "on")] + data[("set1", "holdout")]
        for target in TARGETS:
            ok_t = [t for t in GRID if stats(pooled, t, t_low, use_amb)["auto_precision"] >= target]
            t_sel = min(ok_t) if ok_t else GRID[-1]
            for key in (("set1", "on"), ("set1", "holdout"), ("holdout", "on"), ("holdout", "holdout")):
                s = stats(data[key], t_sel, t_low, use_amb)
                report["selection"].append({"rule": tag, "target": target, "t_auto": t_sel, "set": "/".join(key), **s})
                print(
                    f"{100*target:6.1f}% {t_sel:7.3f} | {'/'.join(key):14s} {100*s['auto_frac']:6.1f} {100*s['auto_precision']:8.1f}% "
                    f"{s['auto_wrong_per_100']:9.1f} {100*s['review_frac']:7.1f} {100*s['review_top3_ok']:10.1f}% "
                    f"{100*s['unmatched_frac']:5.1f} {100*s['out_auto_frac']:8.1f}"
                )
            print()
    out = ROOT / "results" / f"threshold_curve_{time.strftime('%Y%m%d_%H%M%S')}.json"
    out.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"Saved -> {out}")


if __name__ == "__main__":
    main()
