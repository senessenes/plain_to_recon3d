"""Plain-to-Recon inference: map compound names to Recon3D metabolites.

Pipeline: Stage 1 (k-mer + synonym dictionary + SapBERT, top-20) -> Stage 2 (Cross-Encoder
features) -> saved ListwiseNullCalibrator (P(candidate), P(none)) -> assignment
(greedy + threshold by default; Hungarian 1-to-1 optionally).

Command line:
  .venv/bin/python reconcile.py --names "Palmitoyl-CoA" "Grape sugar" "Caffeine"
  .venv/bin/python reconcile.py metabolites.csv --column name -o matches.csv
  .venv/bin/python reconcile.py names.txt -o matches.tsv          # one name per line
  .venv/bin/python reconcile.py metabolites.csv --review -o matches.csv   # mark uncertain matches REVIEW

  .venv/bin/python reconcile.py --import-decisions matches.csv  # store curator decisions

Library:
  from reconcile import Reconciler
  rec = Reconciler()                     # loads models/calibrator_ce_listwise_v2.json
  for r in rec.match(["NADH", "2,5-Diaminovaleric acid"]):
      print(r.query, r.status, r.base_id, r.probability, r.review_reasons)

Status, by default: every name is MATCHED or UNMATCHED. review_reasons is still filled, so MATCHED rows
without a reason are the confirmed ones (AUTO below) and the others are the model's best guess.

Status with --review / match(..., review=True) (review_policy.py + name_evidence.py, results/deney_raporu.md 5g and 5i):
  AUTO       the written name is a known name of the proposed metabolite, and either no other
             metabolite has it or P >= 0.60 with no reason for review: accept
  REVIEW     a proposed match a curator should check; review_reasons says why
             (low_confidence, name_not_in_dictionary, name_of_another_compound,
             name_shared_with:<ids>, isomer_not_stated_in_recon, same_formula_alternative:<ids>, several_names_in_query,
             formula_differs, other_isomer, related_dictionary_name, possible_typo:<ids>, one_of_the_listed_isomers, only_lipid_class_in_recon:<id>)
  UNMATCHED  no candidate reaches tau (0.25): most likely not in Recon3D
In both modes:
  ONE_OF_SEVERAL  the name lists several lipids measured as one signal, "sphingomyelin (d18:1/14:0, d16:1/16:0)":
             base_id (sphmyln18114_hs) is right for one of them only. Not an exact match; do not count it as one.
  CLASS_ONLY the name is a lipid such as "PC(16:0/18:1)" that Recon3D has only as a whole class: base_id is the
             record of the class (pchol_hs). Not an exact match; do not count it as one.
Lipids are read by rules before the model (lipid_rules.py); --no-lipid-rules turns this off.
A match of the model is dropped if the name implies another formula, as "leucylglutamine" for Leucyl-glycine
(name_formula.py); --no-formula-check turns this off.
The default mode makes AUTO a MATCHED and settles a REVIEW by its reason (review_policy.accept_without_review).
source: model, dictionary (an exact name decided against or without the model), lipid_rule or curated.
Curator decisions (curation.py, curation/decisions.tsv) override the model; source=curated.

Methods:
  greedy     (default) every name independently gets its most probable candidate if
             P >= tau. Safe when the list contains the same compound under several names.
  hungarian  global 1-to-1 assignment: no Recon3D metabolite is given to two names. Only use
             it when every input name is known to be a different compound; on the evaluation
             set it loses ~60% of duplicate names.
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

from plain_to_recon.recon_loader import RECON_VERSIONS, load_recon_version
from plain_to_recon.stage1_hybrid import DEFAULT_CACHE, DEFAULT_SYNONYMS, HybridStage1Retriever
from plain_to_recon.curation import NONE, CurationStore, import_decisions
from plain_to_recon.input_filter import repair_symbols
from plain_to_recon.lipid_rules import FATTY, LipidHit, LipidRules
from plain_to_recon.hub import ensure_ce_model
from plain_to_recon.name_evidence import AMBIGUOUS, CHEBI_NAMES, CONFLICT, NO_EVIDENCE, NameEvidence, load_synonyms, split_recon_entries
from plain_to_recon.name_formula import NameFormula, other_isomer
from plain_to_recon.query_rules import apply_stereo_default, clean_query, split_candidate_list
from plain_to_recon.review_policy import (
    NOT_EXACT,
    REASON_AMBIGUOUS, REASON_CANDIDATE_LIST, REASON_CLASS, REASON_CODE, REASON_LIST_HITS, REASON_LISTED, REASON_NO_EVIDENCE,
    REASON_FORMULA, REASON_NO_FATTY, REASON_NO_LIPID, REASON_OTHER_ISOMER, REASON_RELATED, REASON_TYPO, T_AUTO, T_MODEL, accept_without_review,
    heavy_formula, review_reasons,
)
from plain_to_recon.stage2 import FEATURE_NAMES, FEATURE_VERSION, CEScorer, query_slices, run_pipeline
from plain_to_recon.stage3_assigner import ListwiseNullCalibrator, assign_hungarian_with_unmatched

ROOT = Path(__file__).parent
DEFAULT_CALIBRATOR = ROOT / "models" / "calibrator_ce_listwise_v2.json"
SYNONYMS_V2 = ROOT / "data" / "recon3d_synonyms_v2.json"  # ChEBI + VMH, HMDB, LIPID MAPS, SwissLipids, RefMet
SYNONYMS_V3 = ROOT / "data" / "recon3d_synonyms_v3.json"  # v2 + rule-made and VMH-linked names for metabolites v2 lacks
SYNONYMS_V4 = ROOT / "data" / "recon3d_synonyms_v4.json"  # v3 + the Recon3D code and name of all 2,797 metabolites
SYNONYMS_V5 = ROOT / "data" / "recon3d_synonyms_v5.json"  # v4 + the compounds that only Recon3D 3.01 has
# Recon3D version -> its dictionary and its vectors
T_301 = 0.90  # least probability for a compound that only 3.01 has, if no dictionary knows the name (without --review)
VERSION_FILES = {"bigg": (SYNONYMS_V4, DEFAULT_CACHE), "3.01": (SYNONYMS_V5, ROOT / "data" / "recon3d_301_sapbert_fp16.npz")}
CLAUDE_NAMES = ROOT / "data" / "recon3d_names_claude.json"  # written by Claude, not checked by an expert; off by default


@dataclass
class Alternative:
    base_id: str
    recon_name: str
    probability: float


@dataclass
class PartMatch:
    """One name of an "A;B;C" candidate-list cell and its best Recon3D match (None below tau)."""
    part: str
    base_id: str | None
    probability: float


@dataclass
class MatchResult:
    query: str
    status: str  # "MATCHED" or "UNMATCHED"; with review=True "AUTO", "REVIEW" or "UNMATCHED"; for lipids also "ONE_OF_SEVERAL", "CLASS_ONLY"
    base_id: str | None  # with CLASS_ONLY the record of the lipid class
    recon_name: str | None
    probability: float  # calibrated P(assigned candidate is correct); 0 when UNMATCHED; no estimate (0) for a lipid_rule
    p_none: float  # calibrated P(no candidate is correct)
    alternatives: list[Alternative] = field(default_factory=list)  # top candidates, best first
    review_reasons: list[str] = field(default_factory=list)  # empty if the name itself confirms the match
    source: str = "model"  # "model", "dictionary" (exact name overruled the model), "lipid_rule" or "curated"
    parts: list[PartMatch] = field(default_factory=list)  # only for "A;B;C" candidate-list cells


class Reconciler:
    def __init__(
        self,
        calibrator_path: str | Path = DEFAULT_CALIBRATOR,
        model_dir: str | Path | None = None,
        use_chebi: bool = True,
        device: str | None = None,
        query_rules: bool = True,
        curation: str | Path | None | bool = True,
        name_check: bool = True,
        synonyms_path: str | Path | None = None,
        claude_names: bool = False,
        recon: str = "3.01",
        share: Reconciler | None = None,
        lipid_rules: bool = True,
        formula_check: bool = True,
    ) -> None:
        """curation: True = default store (curation/decisions.tsv), a path, or False/None = ignore decisions.
        name_check: require the name itself to confirm a match before AUTO (name_evidence.py).
        recon: "3.01" (default) = all compounds of Recon3D 3.01; "bigg" = only those of the BiGG version.
        With 3.01 each name is first decided among the BiGG compounds, exactly as with "bigg"; see _with_301.
        share: a Reconciler whose loaded models are used (internal).
        lipid_rules: read lipid names by rules before the model (lipid_rules.py).
        formula_check: drop a match whose formula is not the one the name implies (name_formula.py).
        synonyms_path: another dictionary than the one of that version.
        claude_names: add the names that Claude wrote by hand (recon3d_names_claude.json) to the dictionary."""
        self.query_rules = query_rules
        if curation is True:
            self.curation: CurationStore | None = CurationStore()
        elif curation:
            self.curation = CurationStore(curation)
        else:
            self.curation = None
        self.calibrator, self.meta = ListwiseNullCalibrator.load(calibrator_path)
        if self.meta.get("feature_version") != FEATURE_VERSION or tuple(self.meta.get("feature_names", ())) != FEATURE_NAMES:
            raise ValueError(
                f"{calibrator_path} was fit on different Stage 2 features; refit it with fit_calibrator.py"
            )
        model_dir = Path(model_dir or ROOT / self.meta["model_dir"])
        if model_dir.resolve() != (ROOT / self.meta["model_dir"]).resolve():
            print(
                f"[reconcile] warning: calibrator was fit for {self.meta['model_dir']}, using {model_dir}",
                file=sys.stderr,
            )
        self.tau: dict[str, float] = self.meta["tau"]

        self.metabolites = load_recon_version(recon)
        self.only_301 = {m.base_id for m in self.metabolites} - {m.base_id for m in load_recon_version("bigg")}
        self.met_by_id = {m.base_id: m for m in self.metabolites}
        self._names = {m.base_id: m.name for m in self.metabolites}
        self._heavy = {m.base_id: heavy_formula(m.formula) for m in self.metabolites}
        synonyms = load_synonyms(synonyms_path or VERSION_FILES[recon][0], CLAUDE_NAMES if claude_names else None) if use_chebi else None
        self.codes, self.recon_names, synonyms = split_recon_entries(synonyms or {}, self.metabolites)
        self.evidence: NameEvidence | None = None
        if name_check:
            self.evidence = NameEvidence(
                self.metabolites,
                synonyms,
                CHEBI_NAMES if use_chebi else None,
            )
        self.lipids = LipidRules(self.metabolites, synonyms) if lipid_rules and not share else None
        self.formulas: NameFormula | None = None
        if formula_check:
            self.formulas = share.formulas if share else NameFormula(self.metabolites, synonyms)
            self._synonyms = synonyms or {}
        self.retriever = HybridStage1Retriever(
            metabolites=self.metabolites,
            synonyms_path=None,
            synonyms=synonyms,
            cache_path=VERSION_FILES[recon][1],
            device=device,
            encoder=share.retriever.dense if share else None,
        )
        self.scorer = share.scorer if share else CEScorer(ensure_ce_model(model_dir), device=device)
        self.bigg: Reconciler | None = None
        if recon != "bigg":
            self.bigg = Reconciler(calibrator_path, model_dir, use_chebi, device, query_rules, False, name_check,
                                   synonyms_path, claude_names, "bigg", share=self, formula_check=formula_check)

    def score(self, names: list[str]) -> tuple[list[list[tuple[str, float]]], np.ndarray]:
        """Calibrated candidate lists [(base_id, P)] (best first) and P(none) per name."""
        idx = [i for i, n in enumerate(names) if n and n.strip()]
        lists: list[list[tuple[str, float]]] = [[] for _ in names]
        p_none = np.ones(len(names))
        if not idx:
            return lists, p_none
        queries = [names[i].strip() for i in idx]
        if self.query_rules:
            queries = [clean_query(q) for q in queries]
        unique = list(dict.fromkeys(queries))  # list cells repeat the same names many times
        s1, X = run_pipeline(self.retriever, self.scorer, self.met_by_id, unique)
        slices = query_slices(s1)
        pair_p, null_p = self.calibrator.predict(X, slices)
        position = {q: j for j, q in enumerate(unique)}
        for i, query in zip(idx, queries):
            j = position[query]
            cands, (s, e) = s1[j], slices[j]
            cl = [(c.base_id, float(p)) for c, p in zip(cands, pair_p[s:e])]
            cl = sorted(cl, key=lambda x: -x[1])
            if self.query_rules:
                cl = apply_stereo_default(query, cl, self._names)
            lists[i] = cl
            p_none[i] = float(null_p[j])
        return lists, p_none

    def match(
        self,
        names: list[str],
        method: str = "greedy",
        tau: float | None = None,
        top_n: int = 3,
        t_auto: float = T_AUTO,
        review: bool = False,
        t_model: float = T_MODEL,
    ) -> list[MatchResult]:
        """review=False (default): every name is MATCHED or UNMATCHED (review_policy.accept_without_review).
        review=True: AUTO, REVIEW or UNMATCHED."""
        if method not in ("greedy", "hungarian"):
            raise ValueError("method must be 'greedy' or 'hungarian'")
        # Lipids first (not with hungarian, where many lipids would share one class record): a name or a whole "A;B;C" cell that the rules settle never reaches the model
        lipids = [self._lipid_result(n, review) for n in names] if method == "greedy" else [None] * len(names)
        rest = [n for n, x in zip(names, lipids) if x is None]
        args = (rest, method, tau, top_n, t_auto, review, t_model)
        found = self._match(*args) if rest else []
        if self.bigg and rest:
            found = [self._with_301(r, b) for r, b in zip(found, self.bigg._match(*args))]
        others = iter([self._one_of_several(self._lipid_in_list(r, review)) for r in found] if method == "greedy" else found)
        return [x or next(others) for x in lipids]

    # ------------------------------------------------------------ lipids (lipid_rules.py)
    def _lipid_hit(self, name: str) -> LipidHit | None:
        """What the lipid rules say. None: no lipid, or a name that Recon3D or a dictionary has for one single
        compound; such an exact name decides as before."""
        if not self.lipids or not name or not (hit := self._read_lipid(name)):
            return None
        written = " ".join(name.split())
        if written in self.codes or written in self.recon_names:
            return None
        if hit.kind == "one_of" and hit.lipids[0].cls in FATTY:
            return None  # "(20:3n3 or n6)": decided as before
        # "SM(d42:0)" gives only the sum: no dictionary can know which lipid that is
        open_name = hit.kind == "one_of" or all(x.total for x in hit.lipids)
        known = self.evidence.lookup(name) if self.evidence and not open_name else None
        return None if known and known not in self.lipids.class_entries else hit

    def _read_lipid(self, name: str) -> LipidHit | None:
        """The cleaned name, or else the name as written: cleaning takes "[alpha or gamma; (18:3n3 or 6)]" away."""
        return (self.lipids.find(clean_query(name)) if self.query_rules else None) or self.lipids.find(name)

    def _lipid_part(self, part: str) -> LipidHit | None:
        """The same for one name of a cell; a lipid that is the known name of one compound counts as its exact record."""
        if hit := self._lipid_hit(part):
            return hit
        read = self._read_lipid(part)
        known = self.evidence.lookup(part) if read and self.evidence else None
        return replace(read, kind="exact", base_id=known, records=(known,)) if known else None

    def _lipid_result(self, name: str, review: bool) -> MatchResult | None:
        """The result for a lipid, or for an "A;B;C" cell of lipids only; None: the name goes to the model."""
        if not self.lipids or (self.curation and name and self.curation.get(name) is not None):
            return None
        whole = name and self._read_lipid(name)  # "docosapentaenoate (n3 DPA; 22:5n3)" is one name
        parts = [name] if whole else self._parts(name) or [name]
        hits = [(self._lipid_part if len(parts) > 1 else self._lipid_hit)(p) for p in parts]
        if None in hits or (len(parts) > 1 and self.curation and any(self.curation.get(p) is not None for p in parts)):
            return None
        hit = self.lipids.together(hits)
        reasons = [REASON_CANDIDATE_LIST] if len(parts) > 1 and hit.base_id else []
        if hit.kind == "exact":
            status = "MATCHED" if not review else "REVIEW" if reasons else "AUTO"
        elif hit.kind == "one_of":
            found = list(dict.fromkeys(b for b in hit.records if b))
            status = "ONE_OF_SEVERAL"
            reasons.append(REASON_LISTED + (f":{','.join(found)}" if len(found) > 1 else ""))
        else:
            status = "CLASS_ONLY" if hit.kind == "class" else "UNMATCHED"
            reasons.append(f"{REASON_CLASS}:{hit.base_id}" if hit.kind == "class" else
                           REASON_NO_FATTY if all(x.cls in FATTY for x in hit.lipids) else REASON_NO_LIPID)
        return MatchResult(
            query=name, status=status, base_id=hit.base_id, recon_name=self._names[hit.base_id] if hit.base_id else None,
            probability=0.0, p_none=0.0, review_reasons=reasons, source="lipid_rule",
            parts=[PartMatch(p, h.base_id, 0.0) for p, h in zip(parts, hits)] if len(parts) > 1 else [],
        )

    def _one_of_several(self, r: MatchResult) -> MatchResult:
        """The label also for listed isomers that only the name check could read."""
        listed = self.lipids and r.base_id and r.source != "curated" and any(x.startswith(REASON_LISTED) for x in r.review_reasons)
        return replace(r, status="ONE_OF_SEVERAL") if listed else r

    def _lipid_in_list(self, r: MatchResult, review: bool) -> MatchResult:
        """An "A;B;C" cell with other names beside lipids: a class record among them is no exact match."""
        if not self.lipids or not r.parts or r.source == "curated":
            return r
        hits = {p.part: h for p in r.parts if (h := self._lipid_hit(p.part))}
        if not hits:
            return r
        for p in r.parts:
            if p.part in hits:
                p.base_id, p.probability = hits[p.part].base_id, 0.0
        exact = [h.base_id for h in hits.values() if h.kind == "exact"]
        others = sorted((p for p in r.parts if p.part not in hits and p.base_id), key=lambda p: -p.probability)
        if r.base_id and r.base_id in {*exact, *(p.base_id for p in others)}:
            return r
        matched = "REVIEW" if review else "MATCHED"
        if exact or others:  # the model had chosen a record that only fits the class of a lipid in the cell
            bid, p, why = (exact[0], 0.0, []) if exact else (others[0].base_id, others[0].probability, [])
        elif one_of := [h.base_id for h in hits.values() if h.kind == "one_of"]:
            matched, bid, p, why = "ONE_OF_SEVERAL", one_of[0], 0.0, [REASON_LISTED]
        else:
            bid, p = next((h.base_id for h in hits.values() if h.kind == "class"), None), 0.0
            matched, why = ("CLASS_ONLY", [f"{REASON_CLASS}:{bid}"]) if bid else ("UNMATCHED", [])
        return replace(r, status=matched, base_id=bid, recon_name=self._names[bid] if bid else None, probability=p,
                       review_reasons=[REASON_CANDIDATE_LIST, *why] if bid else [], source="model" if others and not exact else "lipid_rule")

    def _with_301(self, r: MatchResult, b: MatchResult) -> MatchResult:
        """r: decided among all compounds of 3.01, b: among those of the BiGG version. A compound that only 3.01 has
        is the answer if the name confirms it and is not as well a confirmed name of b (its exact name always wins),
        or if b has no answer; a name that no dictionary knows needs P >= T_301 then. In all other cases b stands: the added candidates must not change a known match."""
        if r.source == "curated":
            return r
        if r.base_id not in self.only_301:
            return b
        exact = r.source == "dictionary" or not self.evidence or self.evidence.lookup(r.query) == r.base_id
        # That a cell lists several names says nothing about how sure the best of them is
        r_why, b_why = ([k for x in m.review_reasons if (k := x.split(":")[0]) not in (REASON_CANDIDATE_LIST, REASON_LIST_HITS)] for m in (r, b))
        if b.base_id is None:
            guess = REASON_NO_EVIDENCE in r_why or REASON_TYPO in r_why
            return b if guess and r.status == "MATCHED" and r.probability < T_301 else r
        return r if not r_why and (exact or b_why) else b

    def _match(self, names, method, tau, top_n, t_auto, review, t_model) -> list[MatchResult]:
        """match() among the compounds of this one list."""
        if not review:
            return self._match_without_review(names, method, tau, top_n, t_auto, t_model)
        tau = float(self.tau[method] if tau is None else tau)

        # Candidate-list cells ("A;B;C") are scored part by part; everything else as one name.
        parts_of = [self._parts(n) for n in names]
        flat: list[str] = []
        spans: list[tuple[int, int]] = []
        for name, parts in zip(names, parts_of):
            items = parts or [name]
            spans.append((len(flat), len(flat) + len(items)))
            flat.extend(items)
        flat_lists, flat_none = self.score(flat)

        single = [i for i, parts in enumerate(parts_of) if not parts]
        chosen: dict[int, str | None] = {}
        if method == "hungarian":
            assigns = assign_hungarian_with_unmatched(
                [names[i] for i in single], [flat_lists[spans[i][0]] for i in single], threshold=tau
            )
            chosen = {i: a.assigned_base_id for i, a in zip(single, assigns)}
        else:
            for i in single:
                cl = flat_lists[spans[i][0]]
                chosen[i] = cl[0][0] if cl and cl[0][1] >= tau else None

        out: list[MatchResult] = []
        for i, name in enumerate(names):
            s0, s1 = spans[i]
            if parts_of[i]:
                out.append(self._list_result(name, parts_of[i], flat_lists[s0:s1], flat_none[s0:s1], tau, t_auto, top_n))
                continue
            cl, pn, bid = flat_lists[s0], flat_none[s0], chosen[i]
            p = dict(cl).get(bid, 0.0) if bid else 0.0
            source, reasons = "model", []
            by_name = self.evidence if name and method == "greedy" else None
            exact = by_name.lookup(name) if by_name else None
            bridged = by_name.bridge(name) if by_name and exact is None else None
            if bridged and bridged[1] == "exact":
                exact = bridged[0]
            written = " ".join(name.split()) if by_name else ""
            code, recon_name = self.codes.get(written), self.recon_names.get(written)
            curated = self.curation.get(name) if self.curation and name else None
            if curated is not None:
                source = "curated"
                bid = None if curated == NONE else curated
                p = dict(cl).get(bid, 0.0) if bid else 0.0
                status = "AUTO" if bid else "UNMATCHED"
            elif code or (recon_name and recon_name != bid):
                # Written exactly as in Recon3D: the code, or a name the model did not give to its owner
                target = code or recon_name
                if target != bid or p < t_auto:
                    source = "dictionary"
                bid, p = target, dict(cl).get(target, 0.0)
                if code:
                    other = by_name.code_reads_as(code) if written == code else None
                    reasons = [f"{REASON_CODE}:{other}"] if other else []
                elif by_name.check(name, bid) == AMBIGUOUS:
                    reasons = [f"{REASON_AMBIGUOUS}:{','.join(by_name.sharers(name, bid))}"]
                status = "REVIEW" if reasons else "AUTO"
            elif exact is not None:
                # The name is a known name of exactly one Recon3D metabolite: that settles it, even
                # where the model is unsure or prefers a similar name. p stays the model's own estimate.
                if exact != bid or p < t_auto:
                    source = "dictionary"
                bid, p, status = exact, dict(cl).get(exact, 0.0), "AUTO"
            else:
                reasons = self._reasons(name, bid, p, cl, t_auto) if bid else []
                # The model has nothing, or a metabolite the name does not belong to: propose what the
                # dictionaries suggest instead. A suggestion always goes to REVIEW.
                if by_name and (bid is None or by_name.check(name, bid) in (CONFLICT, NO_EVIDENCE)):
                    suggestion = self._suggest(name, bridged, cl)
                    if suggestion and suggestion[0] != bid:
                        source = "dictionary"
                        bid, reasons = suggestion[0], [suggestion[1], *self._contradicts(name, suggestion[0])]
                        p = dict(cl).get(bid, 0.0)
                status = "UNMATCHED" if bid is None else "REVIEW" if reasons else "AUTO"
            out.append(
                MatchResult(
                    query=name,
                    status=status,
                    base_id=bid,
                    recon_name=self.met_by_id[bid].name if bid else None,
                    probability=p,
                    p_none=float(pn),
                    alternatives=[
                        Alternative(b, self.met_by_id[b].name, pp) for b, pp in cl[:top_n]
                    ],
                    review_reasons=reasons,
                    source=source,
                )
            )
        return out

    def _match_without_review(self, names, method, tau, top_n, t_auto, t_model) -> list[MatchResult]:
        """The same decisions as match(), with each REVIEW settled as MATCHED or UNMATCHED. An "A;B;C" cell
        gets the best match among its parts (a confirmed name before a model guess)."""
        tau = float(self.tau[method] if tau is None else tau)
        lists = {i: parts for i, n in enumerate(names) if (parts := self._parts(n))}
        # Parts are matched as names of their own; a decision stored for the whole cell still counts
        whole = {i: self.curation.get(names[i]) if self.curation else None for i in lists}
        flat = [n for i, n in enumerate(names) if i not in lists] + [p for i, ps in lists.items() for p in ps]
        results = iter(self._match(flat, method, tau, top_n, t_auto, True, t_model))

        def settle(r: MatchResult) -> MatchResult:
            confirmed = r.status == "AUTO"
            if confirmed or (r.base_id and accept_without_review(r.review_reasons, r.probability, t_model, tau)):
                r.status = "MATCHED"
            else:
                r.status, r.base_id, r.recon_name, r.probability = "UNMATCHED", None, None, 0.0
            return r

        singles = [settle(next(results)) for i in range(len(names)) if i not in lists]
        out_lists = {}
        for i, parts in lists.items():
            found = [settle(next(results)) for _ in parts]
            hits = sorted((r for r in found if r.base_id), key=lambda r: (bool(r.review_reasons), -r.probability))
            best = hits[0] if hits else found[0]
            bid = {None: best.base_id, NONE: None}.get(whole[i], whole[i])
            out_lists[i] = MatchResult(
                query=names[i], status="MATCHED" if bid else "UNMATCHED", base_id=bid,
                recon_name=self.met_by_id[bid].name if bid else None, probability=best.probability if bid else 0.0,
                p_none=min(r.p_none for r in found),
                alternatives=[Alternative(r.base_id, r.recon_name, r.probability) for r in hits][:top_n],
                review_reasons=[REASON_CANDIDATE_LIST, *best.review_reasons] if bid else [],
                source="curated" if whole[i] is not None else best.source,
                parts=[PartMatch(r.query, r.base_id, r.probability) for r in found],
            )
        rest = iter(singles)
        return [out_lists[i] if i in lists else next(rest) for i in range(len(names))]

    def _parts(self, name: str) -> list[str] | None:
        """Names of an "A;B;C" cell; None for one name, also if Recon3D itself writes it with a ";"."""
        return None if " ".join((name or "").split()) in self.recon_names else split_candidate_list(name)

    def _suggest(self, name: str, bridged: tuple[str, str] | None, cl: list[tuple[str, float]]) -> tuple[str, str] | None:
        """(base id, review reason) for a listed isomer, a related dictionary name or a one-letter typo."""
        if listed := self.evidence.listed_isomer(name):
            return listed, REASON_LISTED
        if bridged:
            return bridged[0], REASON_RELATED
        near = self.evidence.spelling_candidates(name)
        if not near:
            return None
        p = dict(cl)
        ranked = sorted(near, key=lambda b: (-p.get(b, 0.0), b))
        return ranked[0], f"{REASON_TYPO}:{','.join(ranked[:3])}"

    def _reasons(self, name: str, bid: str, p: float, cl: list[tuple[str, float]], t_auto: float) -> list[str]:
        verdict = self.evidence.check(name, bid) if self.evidence else None
        sharers = self.evidence.sharers(name, bid) if verdict == "ambiguous" else None
        only_class = bool(self.evidence) and self.evidence.only_class(name, bid)
        reasons = review_reasons(name, bid, p, cl, self._heavy, t_auto=t_auto, evidence=verdict, sharers=sharers, only_class=only_class)
        return reasons + self._contradicts(name, bid)

    def _contradicts(self, name: str, bid: str) -> list[str]:
        """Reasons against this metabolite that lie in the name itself: another formula, or another isomer."""
        if not self.formulas:
            return []
        other = other_isomer(name, [self._names[bid], *self._synonyms.get(bid, [])])
        return [REASON_FORMULA] * self.formulas.differs(name, bid) + [REASON_OTHER_ISOMER] * other

    def _list_result(
        self,
        name: str,
        parts: list[str],
        part_lists: list[list[tuple[str, float]]],
        part_none,
        tau: float,
        t_auto: float,
        top_n: int,
    ) -> MatchResult:
        """One "A;B;C" cell: never AUTO. Proposes the most probable Recon3D hit among the parts and
        lists every part's match, so a curator can pick (the submitter was not sure either)."""
        part_matches: list[PartMatch] = []
        hits: dict[str, tuple[float, str]] = {}  # base_id -> (best P, part)
        for part, cl in zip(parts, part_lists):
            if cl and cl[0][1] >= tau:
                b, p = cl[0]
                part_matches.append(PartMatch(part, b, p))
                if b not in hits or p > hits[b][0]:
                    hits[b] = (p, part)
            else:
                part_matches.append(PartMatch(part, None, cl[0][1] if cl else 0.0))
        ranked = sorted(hits.items(), key=lambda x: -x[1][0])
        alternatives = [Alternative(b, self.met_by_id[b].name, p) for b, (p, _) in ranked]
        p_none = float(min(part_none)) if len(part_none) else 1.0

        curated = self.curation.get(name) if self.curation else None
        if curated is not None:
            bid = None if curated == NONE else curated
            return MatchResult(
                query=name, status="AUTO" if bid else "UNMATCHED", base_id=bid,
                recon_name=self.met_by_id[bid].name if bid else None,
                probability=hits.get(bid, (0.0, ""))[0] if bid else 0.0, p_none=p_none,
                alternatives=alternatives[: max(top_n, len(alternatives))], source="curated", parts=part_matches,
            )
        if not ranked:
            return MatchResult(query=name, status="UNMATCHED", base_id=None, recon_name=None, probability=0.0,
                               p_none=p_none, parts=part_matches)
        bid, (p, part) = ranked[0]
        cl = part_lists[parts.index(part)]
        reasons = [REASON_CANDIDATE_LIST]
        if len(ranked) > 1:
            reasons.append(f"{REASON_LIST_HITS}:{','.join(b for b, _ in ranked)}")
        reasons += [r for r in self._reasons(part, bid, p, cl, t_auto) if r not in reasons]
        return MatchResult(
            query=name, status="REVIEW", base_id=bid, recon_name=self.met_by_id[bid].name, probability=p,
            p_none=p_none, alternatives=alternatives, review_reasons=reasons, parts=part_matches,
        )


# ----------------------------------------------------------------------------- CLI
def _read_names(path: Path, column: str | None) -> list[str]:
    if path.suffix.lower() in (".csv", ".tsv"):
        delim = "\t" if path.suffix.lower() == ".tsv" else ","
        with path.open("r", encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f, delimiter=delim)
            if not reader.fieldnames:
                return []
            col = column or reader.fieldnames[0]
            if col not in reader.fieldnames:
                raise SystemExit(f"Column {col!r} not in {path} (columns: {reader.fieldnames})")
            return [(row.get(col) or "").strip() for row in reader]
    with path.open("r", encoding="utf-8-sig") as f:
        return [line.strip() for line in f if line.strip()]


def _rows(results: list[MatchResult], top_n: int, only_301: set[str] = frozenset()) -> tuple[list[str], list[list[str]]]:
    header = ["query", "status", "base_id", "recon_name", "probability", "p_none", "review_reasons", "source",
              "decision", "note", "list_parts", "recon3d_version"]
    for k in range(1, top_n + 1):
        header += [f"alt{k}_base_id", f"alt{k}_name", f"alt{k}_probability"]
    rows = []
    for r in results:
        row = [r.query, r.status, r.base_id or "", r.recon_name or "", *(("", "") if r.source == "lipid_rule" else (f"{r.probability:.4f}", f"{r.p_none:.4f}")),
               "; ".join(r.review_reasons), r.source, "", "",
               " | ".join(f"{pm.part} -> {pm.base_id or '-'}" + (f" {pm.probability:.2f}" if pm.base_id and pm.probability else "") for pm in r.parts),
               "" if not r.base_id else "3.01 only" if r.base_id in only_301 else "BiGG and 3.01"]
        for k in range(top_n):
            if k < len(r.alternatives):
                a = r.alternatives[k]
                row += [a.base_id, a.recon_name, f"{a.probability:.4f}"]
            else:
                row += ["", "", ""]
        rows.append(row)
    return header, rows


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Map compound names to Recon3D metabolites.")
    ap.add_argument("input", nargs="?", help=".csv / .tsv (with header) or .txt (one name per line)")
    ap.add_argument("--names", nargs="+", help="Names given directly instead of an input file")
    ap.add_argument("--column", help="Name column in a CSV/TSV input (default: first column)")
    ap.add_argument("-o", "--output", help="Output .csv or .tsv (default: table on stdout)")
    ap.add_argument("--method", choices=["greedy", "hungarian"], default="greedy")
    ap.add_argument("--tau", type=float, help="Acceptance threshold (default: value selected on dev)")
    ap.add_argument("--top-n", type=int, default=3, help="Alternatives reported per name")
    ap.add_argument("--calibrator", default=str(DEFAULT_CALIBRATOR))
    ap.add_argument("--model-dir", help="Cross-Encoder directory (default: the one the calibrator was fit for)")
    ap.add_argument("--no-chebi", action="store_true", help="Disable the offline ChEBI synonym layer")
    ap.add_argument("--no-query-rules", action="store_true", help="Disable name cleaning (GC-MS derivatives, m/z-RT tags, peptides) and the stereo default")
    ap.add_argument("--device", choices=["cpu", "cuda"], help="Default: cuda if available")
    ap.add_argument("--t-auto", type=float, default=T_AUTO, help=f"AUTO threshold (default {T_AUTO}); below it a match goes to REVIEW (with --review)")
    ap.add_argument("--dictionary", choices=["v1", "v2", "v3", "v4", "v5"],
                    help="Synonym dictionary: v1 = ChEBI only; v2 = v1 + VMH, HMDB, LIPID MAPS, SwissLipids, RefMet; "
                         "v3 = v2 + names for metabolites that v2 has no other name for; "
                         "v4 (default with --recon bigg) = v3 + the Recon3D code and name of every metabolite; "
                         "v5 (default) = v4 + the compounds that only Recon3D 3.01 has")
    ap.add_argument("--recon", choices=RECON_VERSIONS, default="3.01",
                    help="3.01 (default): all compounds of Recon3D 3.01; bigg: only those of the BiGG version, for work with the BiGG model")
    ap.add_argument("--claude-names", action="store_true",
                    help="Also use the names that Claude wrote by hand (data/recon3d_names_claude.json; not checked by an expert)")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--review", action="store_true",
                      help="Label names AUTO, REVIEW or UNMATCHED: fewer accepted matches, fewer wrong ones")
    mode.add_argument("--no-review", action="store_true",
                      help="Decide every name: MATCHED or UNMATCHED (this is the default)")
    ap.add_argument("--t-model", type=float, default=T_MODEL,
                    help=f"Without --review: least probability for a name no dictionary knows (default {T_MODEL})")
    ap.add_argument("--no-lipid-rules", action="store_true",
                    help="Turn the lipid step off (it is on by default): lipids go to the model, no CLASS_ONLY and no ONE_OF_SEVERAL")
    ap.add_argument("--no-formula-check", action="store_true",
                    help="Keep matches whose formula is not the one the name implies (by default they are dropped)")
    ap.add_argument("--no-name-check", action="store_true",
                    help="Accept on model probability alone (more AUTO matches, more wrong ones)")
    ap.add_argument("--curation", default=None, help="Curator decision store (default curation/decisions.tsv)")
    ap.add_argument("--no-curation", action="store_true", help="Ignore stored curator decisions")
    ap.add_argument("--import-decisions", metavar="FILE",
                    help="Store the filled 'decision' column (base id or NONE) of a reconcile.py output file, then exit")
    args = ap.parse_args(argv)

    if args.import_decisions:
        store = CurationStore(args.curation) if args.curation else CurationStore()
        valid = {m.base_id for m in load_recon_version(args.recon)}
        n, problems = import_decisions(Path(args.import_decisions), store, valid)
        for msg in problems:
            print(f"[reconcile] {msg}", file=sys.stderr)
        print(f"[reconcile] stored {n} decisions -> {store.path}", file=sys.stderr)
        return
    if bool(args.input) == bool(args.names):
        ap.error("give either an input file or --names")
    names = args.names if args.names else _read_names(Path(args.input), args.column)
    if args.method == "hungarian" and len({n.strip().lower() for n in names if n}) < sum(1 for n in names if n):
        print("[reconcile] warning: identical names in input; hungarian will leave all but one UNMATCHED", file=sys.stderr)

    repaired = [n for n in names if n and repair_symbols(n) != n] if not args.no_query_rules else []
    if repaired:
        print(f"[reconcile] {len(repaired)} names had '_' or '^' for ',' or \"'\"; read as e.g. "
              f"{repaired[0]!r} -> {repair_symbols(repaired[0])!r}", file=sys.stderr)

    t0 = time.perf_counter()
    try:
        rec = Reconciler(args.calibrator, model_dir=args.model_dir, use_chebi=not args.no_chebi, device=args.device,
                         synonyms_path={"v1": DEFAULT_SYNONYMS, "v2": SYNONYMS_V2, "v3": SYNONYMS_V3, "v4": SYNONYMS_V4, "v5": SYNONYMS_V5}.get(args.dictionary),
                         recon=args.recon,
                         claude_names=args.claude_names,
                         query_rules=not args.no_query_rules,
                         name_check=not args.no_name_check,
                         lipid_rules=not args.no_lipid_rules,
                         formula_check=not args.no_formula_check,
                         curation=False if args.no_curation else (args.curation or True))
    except PermissionError as e:  # no access to the trained model on Hugging Face
        raise SystemExit(f"error: {e}") from None
    t1 = time.perf_counter()
    results = rec.match(names, method=args.method, tau=args.tau, top_n=args.top_n, t_auto=args.t_auto,
                        review=args.review, t_model=args.t_model)
    t2 = time.perf_counter()

    header, rows = _rows(results, args.top_n, rec.only_301)
    if args.output:
        out = Path(args.output)
        delim = "\t" if out.suffix.lower() == ".tsv" else ","
        with out.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter=delim)
            w.writerow(header)
            w.writerows(rows)
    else:
        for r in results:
            alt = "; ".join(f"{a.base_id} {a.probability:.2f}" for a in r.alternatives)
            target = f"{r.base_id} ({r.recon_name})" if r.base_id else "-"
            why = f"  <{'; '.join(r.review_reasons)}>" if r.review_reasons else ""
            cur = f"  [{r.source}]" if r.source != "model" else ""
            p = "" if r.source == "lipid_rule" else f"{r.probability:.2f}"
            model = "" if r.source == "lipid_rule" else f"   [none={r.p_none:.2f} | {alt}]"
            print(f"{r.status:14s} {p:>4s}  {r.query!r} -> {target}{model}{why}{cur}")
            for pm in r.parts:
                print(f"            part {pm.part!r} -> {pm.base_id or '-'}" + (f" ({pm.probability:.2f})" if pm.base_id and pm.probability else ""))

    shown = (*(("AUTO", "REVIEW") if args.review else ("MATCHED",)), *NOT_EXACT, "UNMATCHED")
    count_by_status = ", ".join(f"{sum(r.status == s for r in results)} {s}" for s in shown)
    n_cur = sum(r.source == "curated" for r in results)
    tau_used = args.tau if args.tau is not None else rec.tau[args.method]
    print(
        f"[reconcile] {len(results)} names: {count_by_status}"
        f"{f' ({n_cur} from curator decisions)' if n_cur else ''} "
        f"(method={args.method}, tau={tau_used:.2f}, t_auto={args.t_auto:.2f}); load {t1 - t0:.1f}s, match {t2 - t1:.1f}s"
        + (f" -> {args.output}" if args.output else ""),
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
