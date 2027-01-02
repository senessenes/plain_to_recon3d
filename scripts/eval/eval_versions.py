"""Compare dictionaries and modes on eight labelled sets, name by name.

  .venv/bin/python scripts/eval/eval_versions.py run      # data/external/versions_<dict>_<set>.csv; parts can run side by side
  .venv/bin/python scripts/eval/eval_versions.py report                 # tables, results/versions.json

Sets: set1, holdout, fresh (MetaboLights; label = the submitter's database id, corrected by fix_real_labels.py;
<set>_labels1 in the report = the first labels) and metapd, nutrition, metabolon,
humangem (label = the id chosen by metabolic-modelling experts, build_expert_testsets.py). humangem holds the
names written differently from the Recon3D name (hard), humangem_same those written alike (easy).
Names of metapd without a Recon3D id are not proof of absence: the experts may have found none.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import argparse
import csv
import json

from plain_to_recon.review_policy import NOT_EXACT
from scripts.eval.score_real import SETS, load

EXT = ROOT / "data" / "external"
DICTS = {"v1": ROOT / "data" / "recon3d_chebi_synonyms.json", "v2": ROOT / "data" / "recon3d_synonyms_v2.json",
         "v3": ROOT / "data" / "recon3d_synonyms_v3.json",
         "v4": ROOT / "data" / "recon3d_synonyms_v4.json",
         "v5": ROOT / "data" / "recon3d_synonyms_v5.json",  # with the compounds of Recon3D 3.01
         "v3_claude": ROOT / "data" / "recon3d_synonyms_v3.json",  # v3 with --claude-names
         "v2_no_vmh": EXT / "synonyms_v2_no_vmh.json"}  # made by run: metapd and nutrition were labelled by VMH's own lab
REAL = {"set1": "test", "holdout": "holdout", "fresh": "fresh"}  # MetaboLights sets -> data/real_<part>[_v2].csv
ALL_SETS = ("set1", "holdout", "fresh", "metapd", "nutrition", "humangem", "humangem_same", "metabolon")


def rows_of(name: str) -> list[dict]:
    if name in SETS:
        return load(SETS[name])
    path = ROOT / "data" / "real_fresh.csv" if name == "fresh" else EXT / f"expert_{name.removesuffix('_same')}.csv"
    with path.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    if name.startswith("humangem"):
        return [r for r in rows if r["same_as_recon_name"] == str(int(name == "humangem_same"))]
    return rows


def remember(rec) -> None:
    """Both modes judge the same model output."""
    score, cache = rec.score, {}

    def cached(names: list[str]):
        missing = list(dict.fromkeys(n for n in names if n not in cache))
        if missing:
            cache.update(zip(missing, zip(*score(missing))))
        return [cache[n][0] for n in names], [cache[n][1] for n in names]

    rec.score = cached


def run(tags: list[str], sets: list[str]) -> None:
    from reconcile import Reconciler

    if "v2_no_vmh" in tags:
        source = json.loads((EXT / "recon3d_synonyms_v2.sources.json").read_text(encoding="utf-8"))
        names = json.loads(DICTS["v2"].read_text(encoding="utf-8"))
        DICTS["v2_no_vmh"].write_text(json.dumps(
            {b: kept for b, ns in names.items() if (kept := [n for n in ns if source.get(b, {}).get(n) != "vmh"])}), encoding="utf-8")
    for tag in tags:
        rec = Reconciler(curation=False, synonyms_path=DICTS[tag], claude_names=tag.endswith("_claude"), recon="3.01" if tag == "v5" else "bigg")
        remember(rec)
        if rec.bigg:
            remember(rec.bigg)
        for name in sets:
            rows = rows_of(name)
            names = [r["query"] for r in rows]
            with (EXT / f"versions_{tag}_{name}.csv").open("w", encoding="utf-8", newline="") as f:
                w = csv.writer(f)
                w.writerow(["set", "query", "label_status", "accepted", "status", "base_id", "p", "p_none", "source",
                            "reasons", "alternatives", "full_status", "full_base_id"])
                for r, m, u in zip(rows, rec.match(names, review=True), rec.match(names, review=False)):
                    w.writerow([name, r["query"], r["label_status"], r["accepted_base_ids"], m.status, m.base_id or "",
                                f"{m.probability:.4f}", f"{m.p_none:.4f}", m.source, "; ".join(m.review_reasons),
                                " ".join(f"{a.base_id}:{a.probability:.3f}" for a in m.alternatives), u.status, u.base_id or ""])
            print("saved", tag, name, flush=True)


def read(tag: str, name: str, labels: int = 2) -> list[dict]:
    """Stored answers. The MetaboLights sets are judged by the corrected labels (fix_real_labels.py) unless labels=1.
    The names stay those picked with the first labels, so both label versions judge the same answers."""
    with (EXT / f"versions_{tag}_{name}.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    if labels == 2 and name in REAL:
        with (ROOT / "data" / f"real_{REAL[name]}_v2.csv").open(encoding="utf-8") as f:
            new = {r["query"]: r for r in csv.DictReader(f) if r["label_note"]}
        for r in rows:
            if r["query"] in new:
                r.update(label_status=new[r["query"]]["label_status"], accepted=new[r["query"]]["accepted_base_ids"])
    return rows


def counts(rows: list[dict], given) -> dict:
    inr = [r for r in rows if r["label_status"] == "in_recon"]
    out = [r for r in rows if r["label_status"] != "in_recon"]
    ans = [(r, b) for r in inr if (b := given(r))]
    ok = sum(b in r["accepted"].split("|") for r, b in ans)
    return {"n": len(inr), "given": len(ans), "right": ok, "out_n": len(out), "out_given": sum(bool(given(r)) for r in out)}


VIEWS = {
    "AUTO": lambda r: r["base_id"] if r["status"] == "AUTO" else "",
    "AUTO+REVIEW": lambda r: r["base_id"] if r["status"] not in NOT_EXACT else "",
    "no-review": lambda r: r["full_base_id"] if r["full_status"] == "MATCHED" else "",
}


def report() -> None:
    result = []
    for tag in DICTS:
        parts = {s: read(tag, s) for s in ALL_SETS if (EXT / f"versions_{tag}_{s}.csv").exists()}
        parts.update({f"{s}_labels1": read(tag, s, labels=1) for s in REAL if s in parts})
        if "metabolon" in parts:  # labels that the structure does not contradict; of these, names no other set has an answer for
            info = {r["query"]: r for r in rows_of("metabolon")}
            parts["metabolon_ok"] = [r for r in parts["metabolon"] if not info[r["query"]]["label_check"]]
            parts["metabolon_new"] = [r for r in parts["metabolon_ok"] if info[r["query"]]["new_name"] == "1"]
        for name, sub in parts.items():
            for view, given in VIEWS.items():
                c = counts(sub, given)
                result.append({"dict": tag, "set": name, "mode": view, **c})
                print(f"{tag} {name:16s} {view:12s} matched {c['given']:5d}/{c['n']:<5d} {100 * c['given'] / c['n']:5.1f}%  "
                      f"right {100 * c['right'] / max(1, c['given']):5.1f}%  wrong {c['given'] - c['right']:3d}  "
                      f"found {100 * c['right'] / c['n']:5.1f}% | no Recon3D id: {c['out_given']}/{c['out_n']}")
    (ROOT / "results" / "versions.json").write_text(json.dumps(result, indent=1), encoding="utf-8")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "report"])
    ap.add_argument("--dict", nargs="+", choices=list(DICTS), default=["v1", "v2", "v3", "v4"])
    ap.add_argument("--sets", nargs="+", choices=ALL_SETS, default=list(ALL_SETS))
    a = ap.parse_args()
    run(a.dict, a.sets) if a.cmd == "run" else report()
