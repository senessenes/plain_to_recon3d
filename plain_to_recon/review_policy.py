"""AUTO / REVIEW / UNMATCHED policy for reconcile.py.

A proposed match is
  UNMATCHED  if no candidate reaches tau (the calibrator's acceptance threshold, 0.25) and the name
             is not a dictionary name of exactly one Recon3D metabolite,
  AUTO       if the name itself confirms the match (name_evidence.py: exact or stereo) and
             P >= T_AUTO with no other review reason,
  REVIEW     otherwise; the reasons are reported so a curator knows what to check.

The model's probability alone is not enough for AUTO: it is high for near-identical names of
different compounds. T_AUTO and SIBLING_P were chosen on the first MetaboLights set
(threshold_curve.py, README 5g); the effect of the name check is measured by
scripts/eval/eval_auto_accuracy.py (README 5i).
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
REASON_NO_EVIDENCE = "name_not_in_dictionary"
REASON_CONFLICT = "name_of_another_compound"
REASON_AMBIGUOUS = "name_shared_with"
REASON_RELATED = "related_dictionary_name"  # ChEBI connects the names only loosely (stereo form, wider name)
REASON_TYPO = "possible_typo"  # one letter away from a dictionary name: "Olic acid" -> oleate / folate
REASON_ISOMER = "isomer_not_stated_in_recon"  # "cis-vaccenic acid" -> "Vaccenic acid"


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
    evidence: str | None = None,
    sharers: list[str] | None = None,
) -> list[str]:
    """Why a proposed match should be checked by a curator ([] means AUTO).

    evidence: verdict of NameEvidence.check for the chosen metabolite; None skips the name check.
    """
    reasons: list[str] = []
    if probability < t_auto:
        reasons.append(REASON_LOW_CONFIDENCE)
    if evidence == "none":
        reasons.append(REASON_NO_EVIDENCE)
    elif evidence == "conflict":
        reasons.append(REASON_CONFLICT)
    elif evidence == "ambiguous":
        reasons.append(f"{REASON_AMBIGUOUS}:{','.join(sharers)}" if sharers else REASON_ISOMER)
    hf = heavy.get(chosen)
    if hf and evidence != "exact":  # an exact, unique name already tells the isomers apart
        sibs = [b for b, p in candidates[:top_k] if b != chosen and p >= SIBLING_P and heavy.get(b) == hf]
        if sibs:
            reasons.append(f"{REASON_SAME_FORMULA}:{','.join(sibs)}")
    if _CANDIDATE_LIST_RE.search(query or ""):
        reasons.append(REASON_CANDIDATE_LIST)
    return reasons
