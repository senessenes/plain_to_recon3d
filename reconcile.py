"""Plain-to-Recon inference: map compound names to Recon3D metabolites.

Pipeline: Stage 1 (k-mer + ChEBI synonyms + SapBERT, top-20) -> Stage 2 (Cross-Encoder
features) -> saved ListwiseNullCalibrator (P(candidate), P(none)) -> assignment
(greedy + threshold by default; Hungarian 1-to-1 optionally).

Command line:
  .venv/bin/python reconcile.py --names "Palmitoyl-CoA" "Grape sugar" "Caffeine"
  .venv/bin/python reconcile.py metabolites.csv --column name -o matches.csv
  .venv/bin/python reconcile.py names.txt -o matches.tsv          # one name per line

  .venv/bin/python reconcile.py --import-decisions matches.csv  # store curator decisions

Library:
  from reconcile import Reconciler
  rec = Reconciler()                     # loads models/calibrator_ce_listwise_v2.json
  for r in rec.match(["NADH", "2,5-Diaminovaleric acid"]):
      print(r.query, r.status, r.base_id, r.probability, r.review_reasons)

Status (review_policy.py + name_evidence.py, README 5g and 5i):
  AUTO       the written name is a known name of the proposed metabolite, and either no other
             metabolite has it or P >= 0.60 with no reason for review: accept
  REVIEW     a proposed match a curator should check; review_reasons says why
             (low_confidence, name_not_in_dictionary, name_of_another_compound,
             name_shared_with:<ids>, isomer_not_stated_in_recon, same_formula_alternative:<ids>, several_names_in_query,
             related_dictionary_name, possible_typo:<ids>)
  UNMATCHED  no candidate reaches tau (0.25): most likely not in Recon3D
source: model, dictionary (an exact name decided against or without the model) or curated.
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
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from plain_to_recon.recon_loader import load_recon3d
from plain_to_recon.stage1_hybrid import DEFAULT_RECON, DEFAULT_SYNONYMS, HybridStage1Retriever
from plain_to_recon.curation import NONE, CurationStore, import_decisions
from plain_to_recon.input_filter import repair_symbols
from plain_to_recon.hub import ensure_ce_model
from plain_to_recon.name_evidence import CHEBI_NAMES, CONFLICT, NO_EVIDENCE, NameEvidence, load_synonyms
from plain_to_recon.query_rules import apply_stereo_default, clean_query, split_candidate_list
from plain_to_recon.review_policy import (
    REASON_CANDIDATE_LIST, REASON_LIST_HITS, REASON_RELATED, REASON_TYPO, T_AUTO, heavy_formula, review_reasons,
)
from plain_to_recon.stage2 import FEATURE_NAMES, FEATURE_VERSION, CEScorer, query_slices, run_pipeline
from plain_to_recon.stage3_assigner import ListwiseNullCalibrator, assign_hungarian_with_unmatched

ROOT = Path(__file__).parent
DEFAULT_CALIBRATOR = ROOT / "models" / "calibrator_ce_listwise_v2.json"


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
    status: str  # "AUTO", "REVIEW" or "UNMATCHED"
    base_id: str | None
    recon_name: str | None
    probability: float  # calibrated P(assigned candidate is correct); 0 when UNMATCHED
    p_none: float  # calibrated P(no candidate is correct)
    alternatives: list[Alternative] = field(default_factory=list)  # top candidates, best first
    review_reasons: list[str] = field(default_factory=list)  # empty unless status is REVIEW
    source: str = "model"  # "model", "dictionary" (exact name overruled the model) or "curated"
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
    ) -> None:
        """curation: True = default store (curation/decisions.tsv), a path, or False/None = ignore decisions.
        name_check: require the name itself to confirm a match before AUTO (name_evidence.py)."""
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

        self.metabolites = load_recon3d(DEFAULT_RECON)
        self.met_by_id = {m.base_id: m for m in self.metabolites}
        self._names = {m.base_id: m.name for m in self.metabolites}
        self._heavy = {m.base_id: heavy_formula(m.formula) for m in self.metabolites}
        self.evidence: NameEvidence | None = None
        if name_check:
            self.evidence = NameEvidence(
                self.metabolites,
                load_synonyms(DEFAULT_SYNONYMS) if use_chebi else None,
                CHEBI_NAMES if use_chebi else None,
            )
        self.retriever = HybridStage1Retriever(
            metabolites=self.metabolites,
            synonyms_path=DEFAULT_SYNONYMS if use_chebi else None,
            device=device,
        )
        self.scorer = CEScorer(ensure_ce_model(model_dir), device=device)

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
    ) -> list[MatchResult]:
        if method not in ("greedy", "hungarian"):
            raise ValueError("method must be 'greedy' or 'hungarian'")
        tau = float(self.tau[method] if tau is None else tau)

        # Candidate-list cells ("A;B;C") are scored part by part; everything else as one name.
        parts_of = [split_candidate_list(n) for n in names]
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
            curated = self.curation.get(name) if self.curation and name else None
            if curated is not None:
                source = "curated"
                bid = None if curated == NONE else curated
                p = dict(cl).get(bid, 0.0) if bid else 0.0
                status = "AUTO" if bid else "UNMATCHED"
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
                        bid, reasons = suggestion[0], [suggestion[1]]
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

    def _suggest(self, name: str, bridged: tuple[str, str] | None, cl: list[tuple[str, float]]) -> tuple[str, str] | None:
        """(base id, review reason) for a related dictionary name or a one-letter typo."""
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
        return review_reasons(name, bid, p, cl, self._heavy, t_auto=t_auto, evidence=verdict, sharers=sharers)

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


def _rows(results: list[MatchResult], top_n: int) -> tuple[list[str], list[list[str]]]:
    header = ["query", "status", "base_id", "recon_name", "probability", "p_none", "review_reasons", "source",
              "decision", "note", "list_parts"]
    for k in range(1, top_n + 1):
        header += [f"alt{k}_base_id", f"alt{k}_name", f"alt{k}_probability"]
    rows = []
    for r in results:
        row = [r.query, r.status, r.base_id or "", r.recon_name or "", f"{r.probability:.4f}", f"{r.p_none:.4f}",
               "; ".join(r.review_reasons), r.source, "", "",
               " | ".join(f"{pm.part} -> {pm.base_id or '-'}" + (f" {pm.probability:.2f}" if pm.base_id else "") for pm in r.parts)]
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
    ap.add_argument("--t-auto", type=float, default=T_AUTO, help=f"AUTO threshold (default {T_AUTO}); below it a match goes to REVIEW")
    ap.add_argument("--no-name-check", action="store_true",
                    help="Accept on model probability alone (more AUTO matches, more wrong ones)")
    ap.add_argument("--curation", default=None, help="Curator decision store (default curation/decisions.tsv)")
    ap.add_argument("--no-curation", action="store_true", help="Ignore stored curator decisions")
    ap.add_argument("--import-decisions", metavar="FILE",
                    help="Store the filled 'decision' column (base id or NONE) of a reconcile.py output file, then exit")
    args = ap.parse_args(argv)

    if args.import_decisions:
        store = CurationStore(args.curation) if args.curation else CurationStore()
        valid = {m.base_id for m in load_recon3d(DEFAULT_RECON)}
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
    rec = Reconciler(args.calibrator, model_dir=args.model_dir, use_chebi=not args.no_chebi, device=args.device,
                     query_rules=not args.no_query_rules,
                     name_check=not args.no_name_check,
                     curation=False if args.no_curation else (args.curation or True))
    t1 = time.perf_counter()
    results = rec.match(names, method=args.method, tau=args.tau, top_n=args.top_n, t_auto=args.t_auto)
    t2 = time.perf_counter()

    header, rows = _rows(results, args.top_n)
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
            print(f"{r.status:9s} {r.probability:5.2f}  {r.query!r} -> {target}   [none={r.p_none:.2f} | {alt}]{why}{cur}")
            for pm in r.parts:
                print(f"            part {pm.part!r} -> {pm.base_id or '-'}" + (f" ({pm.probability:.2f})" if pm.base_id else ""))

    n = {s: sum(r.status == s for r in results) for s in ("AUTO", "REVIEW", "UNMATCHED")}
    n_cur = sum(r.source == "curated" for r in results)
    tau_used = args.tau if args.tau is not None else rec.tau[args.method]
    print(
        f"[reconcile] {len(results)} names: {n['AUTO']} AUTO, {n['REVIEW']} REVIEW, {n['UNMATCHED']} UNMATCHED"
        f"{f' ({n_cur} from curator decisions)' if n_cur else ''} "
        f"(method={args.method}, tau={tau_used:.2f}, t_auto={args.t_auto:.2f}); load {t1 - t0:.1f}s, match {t2 - t1:.1f}s"
        + (f" -> {args.output}" if args.output else ""),
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
