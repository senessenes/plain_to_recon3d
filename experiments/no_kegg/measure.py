"""The same tests for the model in use and the trial models. Writes only into experiments/no_kegg/results/.

  for i in 0 1 2 3; do .venv/bin/python experiments/no_kegg/measure.py tool $i & done; wait   # a quarter of the names each
  .venv/bin/python experiments/no_kegg/measure.py report    # puts the parts together
  .venv/bin/python experiments/no_kegg/measure.py unknown

tool     the whole tool on eight sets with 5,543 labelled names
unknown  the model alone on the same names, each name first removed from the dictionary
One file per model; a model that has its file already, or has no calibrator yet, is left out.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))

from plain_to_recon.chem_normalizer import normalize_text  # noqa: E402
from plain_to_recon.stage2 import CEScorer  # noqa: E402
from plain_to_recon.stage3_assigner import ListwiseNullCalibrator  # noqa: E402
from reconcile import DEFAULT_CALIBRATOR, SYNONYMS_V4, Reconciler  # noqa: E402
from scripts.eval.eval_protocol import holdout_synonyms  # noqa: E402
from scripts.eval.eval_versions import ALL_SETS, VIEWS, counts, read  # noqa: E402

OUT = HERE / "results"
MODELS = {"in_use": DEFAULT_CALIBRATOR, **{m: HERE / "models" / f"{m}.json" for m in (
    "with_kegg_s42", "with_kegg_s43", "with_kegg_s44", "no_kegg_s42", "no_kegg_s43", "no_kegg_s44")}}


def remember_candidates(rec: Reconciler) -> None:
    """The candidates do not depend on the trained model, so they are looked up once for all models."""
    find, known = rec.retriever.retrieve_batch, {}

    def cached(names, **kw):
        if new := [n for n in dict.fromkeys(names) if n not in known]:
            known.update(zip(new, find(new, **kw)))
        return [known[n] for n in names]
    rec.retriever.retrieve_batch = cached


def remember_scores(rec: Reconciler):
    score, known = type(rec).score, {}

    def cached(names):
        if new := [n for n in dict.fromkeys(names) if n not in known]:
            known.update(zip(new, zip(*score(rec, new))))
        return [known[n][0] for n in names], [known[n][1] for n in names]
    rec.score = cached


class PairScorer:
    """CEScorer that scores a pair once (the two Recon3D versions share most pairs) and sorts by length (less padding)."""

    def __init__(self, folder: Path) -> None:
        self.score, self.known = CEScorer(folder), {}

    def __call__(self, pairs):
        new = sorted({p for p in pairs if p not in self.known}, key=lambda p: (len(p[0]) + len(p[1]), p))
        if new:
            self.known.update(zip(new, self.score(new)))
        return np.array([self.known[p] for p in pairs], dtype=np.float32)


def to_do(pattern: str) -> dict[str, Path]:
    return {m: c for m, c in MODELS.items() if c.exists() and not (OUT / pattern.format(m)).exists()}


def use(rec: Reconciler, calibrator: Path) -> None:
    cal, meta = ListwiseNullCalibrator.load(calibrator)
    scorer = PairScorer(ROOT / meta["model_dir"])
    for r in (rec, rec.bigg):
        if r:
            r.calibrator, r.meta, r.tau, r.scorer = cal, meta, meta["tau"], scorer
            remember_scores(r)


def tool(part: int, parts: int = 4) -> None:
    rows = [r for s in ALL_SETS for r in read("v5", s)][part::parts]  # labels; the answers in them are replaced below
    names = [r["query"] for r in rows]
    rec = Reconciler(curation=False)
    for r in (rec, rec.bigg):
        remember_candidates(r)
    for model, calibrator in to_do(f"answers_{{}}_{part}.csv").items():
        use(rec, calibrator)
        answers = list(zip(rows, rec.match(names, review=True), rec.match(names, review=False)))
        with (OUT / f"answers_{model}_{part}.csv").open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["model", "set", "query", "label_status", "accepted", "status", "base_id", "full_status", "full_base_id", "p"])
            for r, a, b in answers:
                w.writerow([model, r["set"], r["query"], r["label_status"], r["accepted"], a.status, a.base_id or "", b.status,
                            b.base_id or "", f"{b.probability:.4f}"])
        print("part", part, model, flush=True)


def report() -> None:
    rows = [r for p in sorted(OUT.glob("answers_*.csv")) for r in csv.DictReader(p.open(encoding="utf-8"))]
    table = []
    for view in ("no-review", "AUTO"):
        for model in (m for m in MODELS if any(r["model"] == m for r in rows)):
            mine = [r for r in rows if r["model"] == model]
            for name in (*ALL_SETS, "ALL"):
                table.append({"model": model, "mode": view, "set": name, **counts([r for r in mine if name in ("ALL", r["set"])], VIEWS[view])})
            c = table[-1]
            print(f"{model:14s} {view:9s} matched {c['given']}/{c['n']} ({c['given'] / c['n']:.1%})  right {c['right'] / c['given']:.2%}  "
                  f"wrong {c['given'] - c['right']}  | no label: {c['out_given']}/{c['out_n']}")
    (OUT / "tool.json").write_text(json.dumps(table, indent=1))


def unknown() -> None:
    rows = [r for s in ALL_SETS for r in read("v5", s) if r["label_status"] == "in_recon"]
    names = [r["query"] for r in rows]
    known = json.loads(SYNONYMS_V4.read_text(encoding="utf-8"))
    kept, removed = holdout_synonyms(known, {normalize_text(n) for n in names})[:2]
    path = HERE / "data" / "dictionary_without_test_names.json"
    path.write_text(json.dumps(kept), encoding="utf-8")
    print("dictionary names", sum(map(len, known.values())), "->", sum(map(len, kept.values())), "| removed:", removed)
    rec = Reconciler(curation=False, recon="bigg", synonyms_path=path)
    remember_candidates(rec)
    for model, calibrator in to_do("unknown_{}.json").items():
        use(rec, calibrator)
        best = [(c[0] if c else ("", 0.0)) for c in rec.score(names)[0]]
        ok = [b in r["accepted"].split("|") for (b, _), r in zip(best, rows)]
        line = {"model": model, "n": len(rows), "top1": sum(ok)}
        for t in (0.5, 0.9):
            sure = [o for o, (_, p) in zip(ok, best) if p >= t]
            line |= {f"given_{t}": len(sure), f"right_{t}": sum(sure)}
        (OUT / f"unknown_{model}.json").write_text(json.dumps(line, indent=1))
        print(f"{model:14s} first choice right {sum(ok) / len(ok):.1%}", *(
            f"| P>={t}: answered {line[f'given_{t}'] / len(ok):.1%}, right {line[f'right_{t}'] / line[f'given_{t}']:.1%}" for t in (0.5, 0.9)), flush=True)


if __name__ == "__main__":
    command = sys.argv[1]
    tool(int(sys.argv[2])) if command == "tool" else {"report": report, "unknown": unknown}[command]()
