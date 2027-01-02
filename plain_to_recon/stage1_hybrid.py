"""Unified Stage 1 Hybrid Retriever (Interleaved 2 Dense : 1 Sparse)."""

from __future__ import annotations

from plain_to_recon.paths import ROOT

import json
from dataclasses import dataclass
from pathlib import Path

from plain_to_recon.chem_markers import extract_markers, score_marker_compatibility
from plain_to_recon.dense_retriever import DEFAULT_MODEL, SapBERTRetriever
from plain_to_recon.prefilter import ReconPrefilter
from plain_to_recon.recon_loader import ReconMetabolite, load_recon3d

DATA_DIR = ROOT / "data"
DEFAULT_RECON = DATA_DIR / "Recon3D.json"
DEFAULT_CACHE = DATA_DIR / "recon3d_sapbert_fp16.npz"
DEFAULT_SYNONYMS = DATA_DIR / "recon3d_chebi_synonyms.json"


@dataclass
class Stage1Candidate:
    base_id: str
    recon_name: str
    clean_name: str
    formula: str
    has_external_db: bool
    sparse_score: float
    dense_score: float
    marker_adj: float
    source: str  # "both", "dense", or "sparse"
    matched_variant: str = ""


class HybridStage1Retriever:
    """Combines Multi-kmer+Markers+ChEBI (Sparse) and SapBERT (Dense) via 2:1 Interleaving."""

    def __init__(
        self,
        metabolites: list[ReconMetabolite] | None = None,
        recon_path: str | Path = DEFAULT_RECON,
        model_name: str = DEFAULT_MODEL,
        cache_path: str | Path = DEFAULT_CACHE,
        synonyms_path: str | Path | None = DEFAULT_SYNONYMS,
        device: str | None = None,
        synonyms: dict[str, list[str]] | None = None,  # used instead of synonyms_path
        encoder: SapBERTRetriever | None = None,  # shares its loaded model
    ) -> None:
        self.metabolites = (
            metabolites if metabolites is not None else load_recon3d(recon_path)
        )
        self.met_by_id = {m.base_id: m for m in self.metabolites}
        self.met_idx_map = {m.base_id: i for i, m in enumerate(self.metabolites)}

        extra_syns = synonyms
        if synonyms is None and synonyms_path and Path(synonyms_path).exists():
            with Path(synonyms_path).open("r", encoding="utf-8") as f:
                extra_syns = json.load(f)

        self.sparse = ReconPrefilter(self.metabolites, extra_synonyms=extra_syns)
        self.dense = SapBERTRetriever(
            self.metabolites,
            model_name=model_name,
            cache_path=cache_path,
            device=device,
            encoder=encoder,
        )

    def retrieve_batch(
        self,
        queries: list[str],
        top_k: int = 20,
        pool_k: int = 40,
    ) -> list[list[Stage1Candidate]]:
        """Retrieve top_k diverse candidates per query using 2 Dense : 1 Sparse interleaving."""
        dense_batch = self.dense.search_batch(queries, top_k=pool_k)
        results: list[list[Stage1Candidate]] = []

        for q, d_hits in zip(queries, dense_batch):
            s_hits = self.sparse.search(q, top_k=pool_k, hybrid_pure_slots=0)
            s_map = {c.base_id: c.kmer_score for c in s_hits}
            s_var_map = {c.base_id: c.matched_variant for c in s_hits}
            d_map = {h.base_id: h.score for h in d_hits}
            qm = extract_markers(q)

            d_list = [h.base_id for h in d_hits]
            s_list = [c.base_id for c in s_hits]

            merged: list[str] = []
            seen: set[str] = set()
            # Prioritize exact normalized matches (from Recon3D or ChEBI synonyms) first
            for c in s_hits:
                if c.kmer_score >= 0.999 and c.base_id not in seen and len(merged) < top_k:
                    merged.append(c.base_id)
                    seen.add(c.base_id)

            di, si = 0, 0
            while len(merged) < top_k and (di < len(d_list) or si < len(s_list)):
                for _ in range(2):
                    while di < len(d_list) and d_list[di] in seen:
                        di += 1
                    if di < len(d_list) and len(merged) < top_k:
                        merged.append(d_list[di])
                        seen.add(d_list[di])
                        di += 1
                while si < len(s_list) and s_list[si] in seen:
                    si += 1
                if si < len(s_list) and len(merged) < top_k:
                    merged.append(s_list[si])
                    seen.add(s_list[si])
                    si += 1

            cands: list[Stage1Candidate] = []
            for bid in merged:
                m = self.met_by_id[bid]
                in_d = bid in d_map
                in_s = bid in s_map
                src = "both" if (in_d and in_s) else ("dense" if in_d else "sparse")
                ms = score_marker_compatibility(
                    qm, self.sparse.met_markers[self.met_idx_map[bid]], tier2_penalty=0.04
                )
                cands.append(
                    Stage1Candidate(
                        base_id=bid,
                        recon_name=m.name,
                        clean_name=m.clean_name,
                        formula=m.formula,
                        has_external_db=m.has_external_db,
                        sparse_score=s_map.get(bid, 0.0),
                        dense_score=d_map.get(bid, 0.0),
                        marker_adj=ms.adjustment,
                        source=src,
                        matched_variant=s_var_map.get(bid, ""),
                    )
                )
            results.append(cands)

        return results

    def retrieve(self, query: str, top_k: int = 20) -> list[Stage1Candidate]:
        return self.retrieve_batch([query], top_k=top_k)[0]
