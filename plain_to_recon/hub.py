"""Fetch the trained Stage 2 cross-encoder from the Hugging Face Hub when it is not on disk.

The weights (~420 MB) are not in the git repository. The repository is private: log in once with
`.venv/bin/hf auth login` (or set HF_TOKEN) with an account that can read it.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

from plain_to_recon.paths import ROOT

HF_MODEL_REPO = os.environ.get("PLAIN_TO_RECON_HF_REPO", "lalettayin48/plain-to-recon-ce")
HF_MODEL_REVISION = os.environ.get("PLAIN_TO_RECON_HF_REVISION", "53847ccff06f72a00b2cdb320203e88dde985233")  # pinned: matches the calibrator
DEFAULT_CE_DIR = ROOT / "models" / "ce_listwise_v2"
_MODEL_FILES = ["config.json", "model.safetensors", "tokenizer.json", "tokenizer_config.json"]


def ensure_ce_model(model_dir: Path) -> Path:
    """Return model_dir, downloading the published CE into it first if it is missing."""
    if all((model_dir / f).exists() for f in _MODEL_FILES):
        return model_dir
    if model_dir.resolve() != DEFAULT_CE_DIR.resolve():
        raise FileNotFoundError(f"{model_dir}: no model there (only {DEFAULT_CE_DIR.name} can be downloaded)")
    if not HF_MODEL_REPO:
        raise FileNotFoundError(f"{model_dir} is missing and no Hugging Face repository is configured")
    from huggingface_hub import snapshot_download

    print(f"[hub] {model_dir.relative_to(ROOT)} missing; downloading {HF_MODEL_REPO} ...", file=sys.stderr)
    snapshot_download(
        HF_MODEL_REPO,
        revision=HF_MODEL_REVISION,
        local_dir=model_dir,
        allow_patterns=_MODEL_FILES,
    )
    return model_dir
