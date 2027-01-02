"""Training data of models/ce_listwise_v2 without the groups that hold KEGG names. Everything else is unchanged."""
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "data"
for part in ("train", "val"):
    groups = [json.loads(x) for x in (DATA / f"ce_listwise_{part}_v2.jsonl").open(encoding="utf-8")]
    kept = [g for g in groups if "kegg" not in g["source"]]
    with (HERE / "data" / f"listwise_{part}.jsonl").open("w", encoding="utf-8") as f:
        f.writelines(json.dumps(g, ensure_ascii=False) + "\n" for g in kept)
    print(part, len(groups), "->", len(kept), dict(Counter(g["source"] for g in kept)))
