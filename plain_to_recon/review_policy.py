"""AUTO / REVIEW / UNMATCHED policy for reconcile.py.

A proposed match is
  UNMATCHED  if no candidate reaches tau (the calibrator's acceptance threshold, 0.25),
  AUTO       if P >= T_AUTO and no review reason applies,
  REVIEW     otherwise; the reasons are reported so a curator knows what to check.

T_AUTO and SIBLING_P were chosen on the first MetaboLights set and checked on the independent
one (threshold_curve.py, README 5g): AUTO covers ~80-90% of single names with ~99% precision when
the name is in the dictionary, ~68-81% / ~94-97.5% when it is not.
"""

from __future__ import annotations

import re

from plain_to_recon.query_rules import CANDIDATE_LIST_RE as _CANDIDATE_LIST_RE

T_AUTO = 0.60
SIBLING_P = 0.03

REASON_LOW_CONFIDENCE = "low_confidence"
REASON_SAME_FORMULA = "same_formula_alternative"
REASON_CANDIDATE_LIST = "several_names_in_query"
REASON_LIST_HITS = "candidate_list_recon_hits"  # several different Recon3D metabolites in one list



def heavy_formula(formula: str | None) -> str:
    """Formula without hydrogens: equal for duplicates, D/L pairs, positional isomers and charge forms."""
    return re.sub(r"H\d*(?![a-z])", "", formula or "")


def review_reasons(
    query: str,
    chosen: str,
    probability: float,
    candidates: list[tuple[str, float]],
    heavy: dict[str, str],
    t_auto: float = T_AUTO,
    top_k: int = 3,
) -> list[str]:
    """Why a proposed match should be checked by a curator ([] means AUTO)."""
    reasons: list[str] = []
    if probability < t_auto:
        reasons.append(REASON_LOW_CONFIDENCE)
    hf = heavy.get(chosen)
    if hf:
        sibs = [b for b, p in candidates[:top_k] if b != chosen and p >= SIBLING_P and heavy.get(b) == hf]
        if sibs:
            reasons.append(f"{REASON_SAME_FORMULA}:{','.join(sibs)}")
    if _CANDIDATE_LIST_RE.search(query or ""):
        reasons.append(REASON_CANDIDATE_LIST)
    return reasons
