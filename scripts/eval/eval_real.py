"""Evaluate the production pipeline (reconcile.Reconciler) on the real-world MetaboLights set.

Input: data/real_test.csv (build_real_testset.py). Nothing is fit here.

Regimes:
  chebi_on       production setting
  chebi_holdout  ChEBI on, but every synonym equal (normalized) to a test name removed:
                 how the system does when a name is NOT in the dictionary
  chebi_off      no ChEBI layer

Outputs: printed summary, results/eval_real_<time>.json, data/real/errors_<regime>.csv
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
import math
import random
import re
import time
from collections import Counter
from pathlib import Path

import numpy as np

from plain_to_recon.chem_normalizer import expand_variants, normalize_text
from scripts.eval.eval_stage3_e2e import compute_ece
from plain_to_recon.prefilter import ReconPrefilter
from reconcile import DEFAULT_CALIBRATOR, Reconciler

REAL_CSV = ROOT / "data" / "real_test.csv"
CHEBI_JSON = ROOT / "data" / "recon3d_chebi_synonyms.json"

# Rough, transparent categories for error analysis (first match wins)
CATEGORIES = [
    # several candidate annotations in one cell ("A;B;C", "A|B"): not a single compound name
    ("multi_candidate", re.compile(r"[^;|]{2,}\s*[;|]\s*[^;|]{2,}")),
    ("isotope_label", re.compile(r"13C\d*|15N\d*|\b2H\d|-d\d+\b|\(d\d+\)|\bd\d+-|deuterat", re.I)),
    ("lipid_shorthand", re.compile(r"\b(?:PC|PE|PS|PI|PG|PA|LPC|LPE|SM|Cer|TG|TAG|DG|DAG|MG|CE|FA|HexCer|LacCer|CAR|AC|CL)\s*[\(\s-]?\s*[OP]?-?\d+:\d+", re.I)),
    ("lipid_other", re.compile(r"\d+:\d+|acyl|carnitine|phosphatidyl|glycero|ceramide|sphing|cholester|-CoA\b", re.I)),
    ("stereo_or_ion", re.compile(r"^(?:[DL]-|\(?[RS]\)?-)|\b(?:cation|anion|ion|zwitterion|hydrochloride|sodium|potassium)\b", re.I)),
    ("abbreviation", re.compile(r"^[A-Z0-9\-]{2,8}$")),
]


def category(name: str) -> str:
    for cat, pat in CATEGORIES:
        if pat.search(name):
            return cat
    return "other"


def _subset(n: Counter, ok: Counter, asg: Counter, cor: Counter, exclude: set[str]) -> dict:
    keys = [c for c in n if c not in exclude]
    tn, tok = sum(n[c] for c in keys), sum(ok[c] for c in keys)
    ta, tc = sum(asg[c] for c in keys), sum(cor[c] for c in keys)
    return {
        "n": tn,
        "top1_acc": tok / tn if tn else 0.0,
        "top1_acc_ci95": wilson(tok, tn),
        "greedy_precision": tc / ta if ta else 0.0,
        "greedy_recall": tc / tn if tn else 0.0,
    }


def wilson(k: int, n: int, z: float = 1.96) -> list[float]:
    if n == 0:
        return [0.0, 0.0]
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [max(0.0, c - h), min(1.0, c + h)]


def evaluate(rec: Reconciler, rows: list[dict], regime: str, top_n: int = 3, tag: str = "") -> dict:
    names = [r["query"] for r in rows]
    lists, p_none = rec.score(names)
    tau = rec.tau["greedy"]
    sparse = rec.retriever.sparse

    in_rows = [i for i, r in enumerate(rows) if r["label_status"] == "in_recon"]
    out_rows = [i for i, r in enumerate(rows) if r["label_status"] != "in_recon"]
    acc = lambda i: set(rows[i]["accepted_base_ids"].split("|"))  # noqa: E731

    top1_ok, r20, assigned, correct, dict_hit = 0, 0, 0, 0, 0
    w_tot = w_ok = 0.0
    top_p, top_c = [], []
    by_cat: Counter = Counter()
    by_cat_ok: Counter = Counter()
    by_cat_asg: Counter = Counter()
    by_cat_cor: Counter = Counter()
    errors = []
    for i in in_rows:
        cl = lists[i]
        a = acc(i)
        best_id, best_p = (cl[0] if cl else (None, 0.0))
        ok = best_id in a
        top1_ok += ok
        r20 += any(b in a for b, _ in cl)
        top_p.append(best_p)
        top_c.append(1.0 if ok else 0.0)
        if best_p >= tau:
            assigned += 1
            correct += ok
        w = float(rows[i]["n_studies"])
        w_tot += w
        w_ok += w * ok
        variants = expand_variants(rows[i]["query"])
        dict_hit += any(v in sparse._exact_lookup for v in variants)
        cat = category(rows[i]["query"])
        by_cat[cat] += 1
        by_cat_ok[cat] += ok
        by_cat_asg[cat] += best_p >= tau
        by_cat_cor[cat] += ok and best_p >= tau
        if not (ok and best_p >= tau):
            errors.append(
                {
                    "query": rows[i]["query"],
                    "category": cat,
                    "kind": "wrong_top1" if not ok else "correct_but_below_tau",
                    "true_in_top20": any(b in a for b, _ in cl),
                    "accepted": rows[i]["accepted_base_ids"],
                    "accepted_names": " | ".join(rec.met_by_id[b].name for b in sorted(a) if b in rec.met_by_id)[:200],
                    "predicted": best_id or "",
                    "predicted_name": rec.met_by_id[best_id].name if best_id else "",
                    "p": round(best_p, 4),
                    "p_none": round(float(p_none[i]), 4),
                    "alternatives": "; ".join(f"{b}:{p:.2f}" for b, p in cl[1 : top_n + 1]),
                    "n_studies": rows[i]["n_studies"],
                }
            )

    n_in = len(in_rows)
    out_matched = sum(1 for i in out_rows if lists[i] and lists[i][0][1] >= tau)
    tp, tc = np.array(top_p), np.array(top_c)
    res = {
        "regime": regime,
        "n_in_recon": n_in,
        "stage1_recall@20": r20 / n_in,
        "top1_acc": top1_ok / n_in,
        "top1_acc_ci95": wilson(top1_ok, n_in),
        "top1_acc_weighted_by_n_studies": w_ok / w_tot if w_tot else 0.0,
        "tau": tau,
        "greedy_precision": correct / assigned if assigned else 0.0,
        "greedy_recall": correct / n_in,
        "greedy_recall_ci95": wilson(correct, n_in),
        "top1_ece": compute_ece(tp, tc),
        "mean_top1_prob": float(tp.mean()),
        "dictionary_exact_hit_rate": dict_hit / n_in,
        "by_category": {
            c: {
                "n": by_cat[c],
                "top1_acc": by_cat_ok[c] / by_cat[c],
                "greedy_precision": by_cat_cor[c] / by_cat_asg[c] if by_cat_asg[c] else 0.0,
                "greedy_recall": by_cat_cor[c] / by_cat[c],
            }
            for c in by_cat
        },
        "single_name": _subset(by_cat, by_cat_ok, by_cat_asg, by_cat_cor, exclude={"multi_candidate"}),
        "id_not_in_recon": {"n": len(out_rows), "matched_at_tau": out_matched},
    }
    err_path = ROOT / "data" / "real" / f"errors{tag}_{regime}{'' if rec.query_rules else '_norules'}.csv"
    if errors:
        with err_path.open("w", encoding="utf-8", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(errors[0].keys()))
            wr.writeheader()
            wr.writerows(sorted(errors, key=lambda e: (-int(e["n_studies"]), e["query"])))
    res["errors_file"] = str(err_path.relative_to(ROOT))
    return res


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--calibrator", default=str(DEFAULT_CALIBRATOR))
    ap.add_argument("--no-query-rules", action="store_true")
    ap.add_argument("--real-csv", default=str(REAL_CSV))
    ap.add_argument("--n-out", type=int, default=1000, help="id_not_in_recon names to sample")
    ap.add_argument("--seed", type=int, default=3)
    args = ap.parse_args()
    real_csv = Path(args.real_csv)
    tag = "" if real_csv.resolve() == REAL_CSV.resolve() else f"_{real_csv.stem}"
    with real_csv.open("r", encoding="utf-8") as f:
        all_rows = list(csv.DictReader(f))
    in_rows = [r for r in all_rows if r["label_status"] == "in_recon"]
    out_rows = [r for r in all_rows if r["label_status"] != "in_recon"]
    random.Random(args.seed).shuffle(out_rows)
    rows = in_rows + out_rows[: args.n_out]
    print(f"{len(in_rows)} in-Recon3D names + {min(args.n_out, len(out_rows))}/{len(out_rows)} sampled id_not_in_recon names")

    rec = Reconciler(args.calibrator, recon="bigg", query_rules=not args.no_query_rules)
    chebi = json.loads(CHEBI_JSON.read_text(encoding="utf-8"))
    banned = {normalize_text(r["query"]) for r in rows}
    holdout = {}
    removed = 0
    for bid, names in chebi.items():
        kept = [n for n in names if normalize_text(n) not in banned]
        removed += len(names) - len(kept)
        if kept:
            holdout[bid] = kept

    results = {"created": time.strftime("%Y-%m-%d %H:%M:%S"), "calibrator": args.calibrator, "real_csv": str(real_csv), "query_rules": not args.no_query_rules, "regimes": {}}
    for regime, syns in (("chebi_on", chebi), ("chebi_holdout", holdout), ("chebi_off", None)):
        rec.retriever.sparse = ReconPrefilter(rec.metabolites, extra_synonyms=syns)
        res = evaluate(rec, rows, regime, tag=tag)
        if regime == "chebi_holdout":
            res["chebi_synonyms_removed"] = removed
        results["regimes"][regime] = res
        lo, hi = res["top1_acc_ci95"]
        print(
            f"\n=== {regime}: {res['n_in_recon']} real names with an in-Recon3D label ===\n"
            f"Top-1 {100*res['top1_acc']:.1f}% [{100*lo:.1f}, {100*hi:.1f}]  (weighted by #studies {100*res['top1_acc_weighted_by_n_studies']:.1f}%)\n"
            f"Stage 1 R@20 {100*res['stage1_recall@20']:.1f}%  | dictionary exact hit {100*res['dictionary_exact_hit_rate']:.1f}%\n"
            f"Greedy tau={res['tau']:.2f}: precision {100*res['greedy_precision']:.1f}%  recall {100*res['greedy_recall']:.1f}%\n"
            f"Top-1 ECE {res['top1_ece']:.3f} (mean top-1 P {res['mean_top1_prob']:.3f})\n"
            f"id_not_in_recon names matched at tau: {res['id_not_in_recon']['matched_at_tau']}/{res['id_not_in_recon']['n']}"
        )
        for c, d in sorted(res["by_category"].items(), key=lambda x: -x[1]["n"]):
            print(f"   {c:16s} n={d['n']:4d}  top-1 {100*d['top1_acc']:.1f}%  P {100*d['greedy_precision']:.1f}%  R {100*d['greedy_recall']:.1f}%")
        sn = res["single_name"]
        print(f"   SINGLE NAMES (no multi_candidate) n={sn['n']}: top-1 {100*sn['top1_acc']:.1f}%  P {100*sn['greedy_precision']:.1f}%  R {100*sn['greedy_recall']:.1f}%")

    out = ROOT / "results" / f"eval_real{tag}{'' if rec.query_rules else '_norules'}_{time.strftime('%Y%m%d_%H%M%S')}.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved -> {out}")


if __name__ == "__main__":
    main()
