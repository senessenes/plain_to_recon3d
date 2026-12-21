"""Upload the Stage 2 cross-encoder (models/ce_listwise_v2) and its calibrator to the Hugging Face Hub.

Needs `.venv/bin/hf auth login` first (a token with write access). SapBERT is not uploaded: it is
the unmodified public model cambridgeltl/SapBERT-from-PubMedBERT-fulltext.

  .venv/bin/python scripts/release/upload_to_hub.py --repo <user>/plain-to-recon-ce            # private
  .venv/bin/python scripts/release/upload_to_hub.py --repo <user>/plain-to-recon-ce --dry-run
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import argparse  # noqa: E402
import json  # noqa: E402

MODEL_DIR = ROOT / "models" / "ce_listwise_v2"
CALIBRATOR = ROOT / "models" / "calibrator_ce_listwise_v2.json"
FILES = ["config.json", "model.safetensors", "tokenizer.json", "tokenizer_config.json"]

CARD = """---
base_model: cambridgeltl/SapBERT-from-PubMedBERT-fulltext
library_name: transformers
pipeline_tag: text-classification
language:
- en
tags:
- biomedical
- metabolomics
- entity-linking
- cross-encoder
- recon3d
---

# Plain-to-Recon Stage 2 cross-encoder (`ce_listwise_v2`)

Re-ranker of the Plain-to-Recon pipeline, which maps a compound **name alone** (no formula, mass or
database ID) to a metabolite of the human metabolic model **Recon3D** (2,797 base metabolites).

- **Architecture:** `BertForSequenceClassification` (1 logit), fine-tuned from
  [SapBERT-from-PubMedBERT-fulltext](https://huggingface.co/cambridgeltl/SapBERT-from-PubMedBERT-fulltext).
- **Input:** a pair `(query name, candidate text)`; the candidate text is built by
  `plain_to_recon.recon_loader.format_candidate_text`. The logit is one of several features: raw
  scores are **not** probabilities. Use the calibrator (`calibrator_ce_listwise_v2.json`, a softmax
  over [no match, candidates]) and the pipeline code; the model is not meant to be used on its own.
- **Training:** listwise (InfoNCE + BCE), 1 positive + 7 SapBERT hard negatives per group. Positives
  are Recon3D names, their rule-based variants and non-test KEGG compound synonyms; names of
  metabolites without database links are augmented with a perturbation generator.

## Results (whole pipeline, model + calibrator, greedy assignment, tau = 0.25)

Real MetaboLights metabolite names of human studies, labelled through the submitters' ChEBI/HMDB IDs.

| Set | ChEBI synonym table | Top-1 | Precision / Recall |
|---|---|---|---|
| Set 1 (80 studies, 1,227 names) | on | 94.3% | 96.5% / 93.4% |
| Set 1 | names removed (holdout) | 89.3% | 93.4% / 87.5% |
| Independent set (80 other studies, 434 single names) | on | 87.8% | 92.6% / 84.1% |
| Independent set | names removed (holdout) | 82.5% | 90.1% / 77.6% |

With the review policy (AUTO at P >= 0.60 and no same-formula alternative), 68-90% of names are
matched automatically at 94.3-99.0% precision, depending on the set and on whether the ChEBI table
knows the name; the rest go to a curator.

## Limitations

- English names only; trained and calibrated for Recon3D, not other models.
- Lipid shorthand, isotope labels and stereo/ion variants are the weakest categories.
- The training data includes KEGG compound names; check the KEGG terms before any redistribution
  of this model. No license has been chosen yet.
"""


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo", required=True, help="<user or org>/<name>")
    ap.add_argument("--public", action="store_true", help="create the repository as public (default: private)")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    missing = [f for f in FILES if not (MODEL_DIR / f).exists()] + ([] if CALIBRATOR.exists() else [CALIBRATOR.name])
    if missing:
        raise SystemExit(f"missing files: {missing}")
    meta = json.loads(CALIBRATOR.read_text(encoding="utf-8"))["metadata"]
    if meta["model_dir"] != "models/ce_listwise_v2":
        raise SystemExit(f"calibrator was fit for {meta['model_dir']}")

    from huggingface_hub import CommitOperationAdd, HfApi

    ops = [CommitOperationAdd(f, str(MODEL_DIR / f)) for f in FILES]
    ops.append(CommitOperationAdd(CALIBRATOR.name, str(CALIBRATOR)))
    ops.append(CommitOperationAdd("README.md", CARD.encode("utf-8")))
    total = sum((MODEL_DIR / f).stat().st_size for f in FILES) + CALIBRATOR.stat().st_size
    print(f"{args.repo} ({'public' if args.public else 'private'}): {[o.path_in_repo for o in ops]}, {total / 1e6:.0f} MB")
    if args.dry_run:
        return
    api = HfApi()
    url = api.create_repo(args.repo, repo_type="model", private=not args.public, exist_ok=True)
    info = api.create_commit(
        args.repo,
        operations=ops,
        commit_message="Upload ce_listwise_v2 cross-encoder and calibrator",
        repo_type="model",
    )
    print(f"Uploaded -> {url}\ncommit {info.oid}")


if __name__ == "__main__":
    main()
