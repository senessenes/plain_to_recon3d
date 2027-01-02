"""Names of the tumor atlas answer key (Recon3D part): right answers of each model. Prints only totals; the key stays out of git."""
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from experiments.no_kegg.measure import MODELS, remember_candidates, use  # noqa: E402
from reconcile import Reconciler  # noqa: E402

key = {r["name"]: r for r in csv.DictReader((ROOT / "data/external/tumor_atlas/known_links_answer_key.csv").open(encoding="utf-8")) if "econ" in r["model"]}
rec = Reconciler(curation=False)
for r in (rec, rec.bigg):
    remember_candidates(r)
for model, calibrator in MODELS.items():
    if calibrator.exists():
        use(rec, calibrator)
        got = {m.query: m.base_id.replace("__", "_") for m in rec.match(list(key)) if m.status == "MATCHED"}
        strict = sum(got.get(n) == k["correct_entry"] for n, k in key.items())
        wide = sum(got.get(n) in {k["correct_entry"], *k["double_entries"].replace(";", " ").replace("|", " ").split()} for n, k in key.items())
        print(f"{model:14s} answered {len(got)}/{len(key)}  right {strict}  with double entries {wide}", flush=True)
