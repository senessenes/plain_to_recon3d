"""Stage 1 Multi-kmer Candidate Pre-filter with Chemical Marker Reward/Penalty."""

from __future__ import annotations

import math
from collections import Counter, defaultdict
from dataclasses import dataclass

import numpy as np

from plain_to_recon.chem_markers import MarkerScore, extract_markers, score_marker_compatibility
from plain_to_recon.chem_normalizer import expand_variants, normalize_text
from plain_to_recon.nomenclature import builtin_synonyms
from plain_to_recon.recon_loader import ReconMetabolite


@dataclass
class Candidate:
    base_id: str
    recon_name: str
    clean_name: str
    formula: str
    has_external_db: bool
    final_score: float
    kmer_score: float
    marker_score: MarkerScore
    matched_variant: str
    query_variant: str


def extract_multi_kmers(
    text: str,
    ks: tuple[int, ...] = (2, 3, 4),
    weights: tuple[float, ...] = (0.15, 0.45, 0.40),
) -> dict[tuple[int, str], float]:
    """Extract weighted multi-scale character k-mers with boundary padding."""
    if not text:
        return {}
    padded = f"^{text}$"
    counts: dict[tuple[int, str], float] = {}
    for k, w in zip(ks, weights):
        if len(padded) < k:
            counts[(k, padded)] = w
            continue
        local = Counter(padded[i : i + k] for i in range(len(padded) - k + 1))
        for gram, cnt in local.items():
            # Sublinear TF weighting (1 + log(cnt)) * scale_weight
            counts[(k, gram)] = (1.0 + math.log(cnt)) * w
    return counts


class ReconPrefilter:
    """Multi-kmer inverted-index pre-filter with variant expansion and chemical marker scoring."""

    def __init__(
        self,
        metabolites: list[ReconMetabolite],
        ks: tuple[int, ...] = (2, 3, 4),
        k_weights: tuple[float, ...] = (0.15, 0.45, 0.40),
        extra_synonyms: dict[str, list[str]] | None = None,
    ) -> None:
        self.metabolites = metabolites
        self.ks = ks
        self.k_weights = k_weights

        # Precompute chemical markers for each base metabolite
        self.met_markers: list[tuple[frozenset[str], frozenset[str]]] = [
            extract_markers(m.clean_name, m.base_id) for m in metabolites
        ]

        # Build expanded variants table: variant_idx -> (met_idx, variant_text)
        self._variants: list[tuple[int, str]] = []
        self._exact_lookup: dict[str, list[int]] = defaultdict(list)

        for met_idx, m in enumerate(metabolites):
            variants = expand_variants(m.clean_name, bigg_id=m.base_id)
            seen_v: set[str] = set(variants)
            # Rule-generated full names for abbreviation-only Recon3D names (ATP, DGDP, ...)
            for syn in builtin_synonyms(m.clean_name):
                ns = normalize_text(syn)
                if ns and ns not in seen_v:
                    seen_v.add(ns)
                    variants.append(ns)
            if extra_synonyms and m.base_id in extra_synonyms:
                for syn in extra_synonyms[m.base_id]:
                    ns = normalize_text(syn)
                    if ns and len(ns) >= 2 and ns not in seen_v:
                        seen_v.add(ns)
                        variants.append(ns)
            for v in variants:
                self._variants.append((met_idx, v))
                self._exact_lookup[v].append(met_idx)

        # Build IDF-weighted inverted index over all variants
        raw_vecs: list[dict[tuple[int, str], float]] = []
        df: Counter[tuple[int, str]] = Counter()
        for _, v in self._variants:
            vec = extract_multi_kmers(v, ks=self.ks, weights=self.k_weights)
            raw_vecs.append(vec)
            for gram in vec:
                df[gram] += 1

        n_docs = len(self._variants)
        self._idf: dict[tuple[int, str], float] = {
            gram: math.log((n_docs + 1) / (freq + 1)) + 1.0
            for gram, freq in df.items()
        }

        postings: dict[tuple[int, str], list[tuple[int, float]]] = defaultdict(list)
        for v_idx, vec in enumerate(raw_vecs):
            weighted = {g: val * self._idf[g] for g, val in vec.items()}
            norm = math.sqrt(sum(val * val for val in weighted.values())) or 1.0
            for g, val in weighted.items():
                postings[g].append((v_idx, val / norm))
        self._postings: dict[tuple[int, str], tuple[np.ndarray, np.ndarray]] = {
            g: (np.array([i for i, _ in ps], dtype=np.int64), np.array([w for _, w in ps], dtype=np.float64))
            for g, ps in postings.items()
        }
        self._variant_met = np.array([met_idx for met_idx, _ in self._variants], dtype=np.int64)
        self._met_start = np.unique(self._variant_met, return_index=True)[1]  # variants are grouped by metabolite

    @property
    def num_variants(self) -> int:
        return len(self._variants)

    def _query_vector(self, text: str) -> dict[tuple[int, str], float]:
        vec = extract_multi_kmers(text, ks=self.ks, weights=self.k_weights)
        default_idf = math.log(len(self._variants) + 1) + 1.0
        weighted = {g: val * self._idf.get(g, default_idf) for g, val in vec.items()}
        norm = math.sqrt(sum(val * val for val in weighted.values())) or 1.0
        return {g: val / norm for g, val in weighted.items()}

    def search(
        self,
        query: str,
        top_k: int = 10,
        shortlist_size: int = 80,
        use_markers: bool = True,
        tier1_reward: float = 0.12,
        tier1_penalty: float = 0.28,
        tier2_reward: float = 0.06,
        tier2_penalty: float = 0.04,
        hybrid_pure_slots: int = 3,
    ) -> list[Candidate]:
        """Return top-k Recon3D candidates scored by multi-kmer + chemical marker compatibility."""
        q_variants = expand_variants(query)
        if not q_variants:
            return []

        q_markers = extract_markers(query)

        # Track best (kmer_score, matched_variant, query_variant) per base metabolite
        best_per_met: dict[int, tuple[float, str, str]] = {}

        # 1. Exact normalized match check
        for qv in q_variants:
            for met_idx in self._exact_lookup.get(qv, ()):
                prev = best_per_met.get(met_idx)
                if prev is None or 1.0 > prev[0]:
                    best_per_met[met_idx] = (1.0, qv, qv)

        # 2. Inverted-index multi-kmer cosine similarity
        n_docs = len(self._variants)
        scored: list[tuple[str, np.ndarray, np.ndarray]] = []
        keep = np.zeros(len(self._met_start), dtype=bool)
        for qv in q_variants:
            hits = [(q_w, self._postings[g]) for g, q_w in self._query_vector(qv).items() if g in self._postings]
            if not hits:
                continue
            v_all = np.concatenate([idx for _, (idx, _) in hits])
            sims = np.bincount(v_all, weights=np.concatenate([q_w * w for q_w, (_, w) in hits]), minlength=n_docs)
            scored.append((qv, v_all, sims))
            # Only metabolites among the best of some query variant can reach the shortlist
            met_max = np.maximum.reduceat(sims, self._met_start)
            if len(met_max) > shortlist_size:
                keep |= met_max >= np.partition(met_max, -shortlist_size)[-shortlist_size]
            else:
                keep[:] = True

        for qv, v_all, sims in scored:
            v_all = v_all[keep[self._variant_met[v_all]]]
            # Best variant per metabolite; ties go to the variant reached first (gram order)
            touched, first = np.unique(v_all, return_index=True)
            touched = touched[np.argsort(first)]
            mets, sim_t = self._variant_met[touched], sims[touched]
            by_sim = np.argsort(-sim_t, kind="stable")
            best_mets, pos = np.unique(mets[by_sim], return_index=True)
            best = by_sim[pos]
            order = np.argsort(np.unique(mets, return_index=True)[1])
            for met_idx, v_idx, sim in zip(
                best_mets[order].tolist(), touched[best][order].tolist(), sim_t[best][order].tolist()
            ):
                prev = best_per_met.get(met_idx)
                if prev is None or sim > prev[0]:
                    best_per_met[met_idx] = (sim, self._variants[v_idx][1], qv)

        # 3. Take top shortlist by raw k-mer score, then apply chemical marker reward/penalty
        shortlist = sorted(
            best_per_met.items(), key=lambda item: item[1][0], reverse=True
        )[:shortlist_size]

        candidates: list[Candidate] = []
        for met_idx, (kmer_sim, matched_var, q_var) in shortlist:
            m = self.metabolites[met_idx]
            ms = score_marker_compatibility(
                q_markers,
                self.met_markers[met_idx],
                tier1_reward=tier1_reward,
                tier1_penalty=tier1_penalty,
                tier2_reward=tier2_reward,
                tier2_penalty=tier2_penalty,
            )
            final_score = (kmer_sim + ms.adjustment) if use_markers else kmer_sim
            candidates.append(
                Candidate(
                    base_id=m.base_id,
                    recon_name=m.name,
                    clean_name=m.clean_name,
                    formula=m.formula,
                    has_external_db=m.has_external_db,
                    final_score=final_score,
                    kmer_score=kmer_sim,
                    marker_score=ms,
                    matched_variant=matched_var,
                    query_variant=q_var,
                )
            )

        candidates.sort(key=lambda c: c.final_score, reverse=True)
        if not use_markers or hybrid_pure_slots <= 0:
            return candidates[:top_k]

        # Hybrid union: take primary marker-ranked slots, then guarantee top pure-kmer
        # candidates are not evicted from the top_k candidate pool.
        pure_ranked = sorted(candidates, key=lambda c: c.kmer_score, reverse=True)
        primary_slots = max(1, top_k - hybrid_pure_slots)
        selected: list[Candidate] = candidates[:primary_slots]
        seen_ids = {c.base_id for c in selected}

        for c in pure_ranked:
            if len(selected) >= top_k:
                break
            if c.base_id not in seen_ids:
                selected.append(c)
                seen_ids.add(c.base_id)

        # Fill any remaining slots from marker-ranked list
        for c in candidates[primary_slots:]:
            if len(selected) >= top_k:
                break
            if c.base_id not in seen_ids:
                selected.append(c)
                seen_ids.add(c.base_id)

        return selected
