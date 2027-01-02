"""Dense Bi-Encoder retriever (SapBERT) for Stage 1 hybrid candidate generation."""

from __future__ import annotations

from plain_to_recon.paths import ROOT

import hashlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import torch
from transformers import AutoModel, AutoTokenizer

from plain_to_recon.recon_loader import ReconMetabolite

_LOCAL_SAPBERT = ROOT / "models" / "sapbert"
SAPBERT_HUB = "cambridgeltl/SapBERT-from-PubMedBERT-fulltext"
SAPBERT_REVISION = "090663c3ae57bf35ffe4d0d468a2a88d03051a4d"  # the commit models/sapbert was downloaded from
DEFAULT_MODEL = str(_LOCAL_SAPBERT) if _LOCAL_SAPBERT.exists() else SAPBERT_HUB


def model_key(model_name: str) -> str:
    """Cache-fingerprint name of a model: the local SapBERT copy and its hub commit are the same model."""
    return "sapbert" if model_name == SAPBERT_HUB else Path(model_name).name


@dataclass
class DenseHit:
    base_id: str
    recon_name: str
    score: float
    met_idx: int


class SapBERTRetriever:
    """Bi-Encoder retriever with cached float16 Recon3D embeddings."""

    def __init__(
        self,
        metabolites: list[ReconMetabolite],
        model_name: str = DEFAULT_MODEL,
        cache_path: str | Path | None = None,
        device: str | None = None,
        encoder: SapBERTRetriever | None = None,
    ) -> None:
        """encoder: a retriever whose loaded model is used instead of loading it again."""
        self.metabolites = metabolites
        self.model_name = model_name
        self.device = device or ("cuda" if torch.cuda.is_available() else "cpu")

        revision = {"revision": SAPBERT_REVISION} if model_name == SAPBERT_HUB else {}
        if encoder:
            self.tokenizer, self.model = encoder.tokenizer, encoder.model
        else:
            self.tokenizer = AutoTokenizer.from_pretrained(model_name, **revision)
            self.model = AutoModel.from_pretrained(model_name, **revision).to(self.device)
            self.model.eval()

        texts = [m.clean_name or m.name for m in metabolites]
        # The cache is valid only for exactly these texts and this model: a row-count check
        # alone silently reuses stale vectors after a change in name cleaning.
        fingerprint = hashlib.sha1(
            "\x1f".join([model_key(model_name), *texts]).encode("utf-8")
        ).hexdigest()

        cache = Path(cache_path) if cache_path else None
        if cache and cache.exists():
            npz = np.load(cache)
            if "fingerprint" in npz.files and str(npz["fingerprint"]) == fingerprint:
                self.embeddings = npz["embeddings"].astype(np.float32)
                return

        self.embeddings = self.encode(texts, batch_size=128)
        if cache:
            cache.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(
                cache,
                embeddings=self.embeddings.astype(np.float16),
                fingerprint=np.array(fingerprint),
            )

    @torch.inference_mode()
    def encode(self, texts: list[str], batch_size: int = 128, max_length: int = 48) -> np.ndarray:
        """Encode compound names into L2-normalized CLS embeddings."""
        all_vecs: list[np.ndarray] = []
        for i in range(0, len(texts), batch_size):
            batch = texts[i : i + batch_size]
            enc = self.tokenizer(
                batch,
                padding=True,
                truncation=True,
                max_length=max_length,
                return_tensors="pt",
            ).to(self.device)
            out = self.model(**enc)
            # SapBERT uses [CLS] token representation
            cls_emb = out.last_hidden_state[:, 0, :]
            cls_emb = torch.nn.functional.normalize(cls_emb, p=2, dim=-1)
            all_vecs.append(cls_emb.cpu().numpy().astype(np.float32))
        return np.vstack(all_vecs) if all_vecs else np.zeros((0, 768), dtype=np.float32)

    def search_batch(self, queries: list[str], top_k: int = 20) -> list[list[DenseHit]]:
        """Batch-encode queries and return top_k cosine similarity hits for each."""
        q_embs = self.encode(queries, batch_size=128)
        # (N_queries, N_mets) cosine similarity matrix
        sims = q_embs @ self.embeddings.T
        results: list[list[DenseHit]] = []
        for row_sims in sims:
            if top_k < len(row_sims):
                top_idx = np.argpartition(-row_sims, top_k)[:top_k]
                top_idx = top_idx[np.argsort(-row_sims[top_idx])]
            else:
                top_idx = np.argsort(-row_sims)
            hits = [
                DenseHit(
                    base_id=self.metabolites[int(idx)].base_id,
                    recon_name=self.metabolites[int(idx)].name,
                    score=float(row_sims[idx]),
                    met_idx=int(idx),
                )
                for idx in top_idx
            ]
            results.append(hits)
        return results

    def search(self, query: str, top_k: int = 20) -> list[DenseHit]:
        return self.search_batch([query], top_k=top_k)[0]
