"""Fetch the trained Stage 2 cross-encoder from the Hugging Face Hub when it is not on disk.

The weights (~420 MB) are not in the git repository. Access is given on request: ask for it on the model
page, then log in once with `.venv/bin/hf auth login` (or set HF_TOKEN) with the approved account.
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
    from huggingface_hub.errors import RepositoryNotFoundError  # also the parent of GatedRepoError

    print(f"[hub] {model_dir.relative_to(ROOT)} missing; downloading {HF_MODEL_REPO} ...", file=sys.stderr)
    try:
        snapshot_download(
            HF_MODEL_REPO,
            revision=HF_MODEL_REVISION,
            local_dir=model_dir,
            allow_patterns=_MODEL_FILES,
        )
    except RepositoryNotFoundError:
        pass
    # Without access the Hub raises, or only returns the folder if something is already in it
    if not all((model_dir / f).exists() for f in _MODEL_FILES):
        raise PermissionError(
            f"the trained model could not be downloaded. Ask for access on https://huggingface.co/{HF_MODEL_REPO}, "
            "then log in with `.venv/bin/hf auth login` and run this again (see README, section 1). "
            "If you already have access, check your internet connection."
        )
    return model_dir
