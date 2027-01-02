"""AUTO / REVIEW / UNMATCHED policy for reconcile.py.

A proposed match is
  UNMATCHED  if no candidate reaches tau (the calibrator's acceptance threshold, 0.25) and the name
             is not a dictionary name of exactly one Recon3D metabolite,
  AUTO       if the name itself confirms the match (name_evidence.py: exact or stereo) and
             P >= T_AUTO with no other review reason,
  REVIEW     otherwise; the reasons are reported so a curator knows what to check.

The model's probability alone is not enough for AUTO: it is high for near-identical names of
different compounds. T_AUTO and SIBLING_P were chosen on the first MetaboLights set
(threshold_curve.py, results/deney_raporu.md 5g); the effect of the name check is measured by
scripts/eval/eval_auto_accuracy.py (results/deney_raporu.md 5i).
"""

from __future__ import annotations

import re

from plain_to_recon.query_rules import CANDIDATE_LIST_RE as _CANDIDATE_LIST_RE

NOT_EXACT = ("ONE_OF_SEVERAL", "CLASS_ONLY")  # statuses whose base_id is no exact match; never count them as one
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
REASON_CODE = "code_also_a_name"  # "nac" is the code of nicotinate and an abbreviation of N-acetylcysteine
# "sphingomyelin (d18:1/14:0, d16:1/16:0)" -> the record of d18:1/14:0; ":<ids>" follows if several of them have one
REASON_LISTED = "one_of_the_listed_isomers"
REASON_CLASS = "only_lipid_class_in_recon"  # "ceramide (d18:1/20:0)" -> "Ceramide": the fatty acids are not in Recon3D
REASON_NO_LIPID = "lipid_class_not_in_recon"  # "PC(P-16:0/18:1)": neither the lipid nor its class is in Recon3D
REASON_NO_FATTY = "lipid_not_in_recon"  # "3-hydroxyhexanoylcarnitine": Recon3D has other acylcarnitines, not this one
REASON_FORMULA = "formula_differs"  # "leucylglutamine" -> Leucyl-glycine: a part of the name is missing (name_formula.py)
REASON_OTHER_ISOMER = "other_isomer"  # "allo-threonine" -> L-Threonine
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
    only_class: bool = False,
) -> list[str]:
    """Why a proposed match should be checked by a curator ([] means AUTO).

    evidence: verdict of NameEvidence.check for the chosen metabolite; None skips the name check.
    only_class: result of NameEvidence.only_class.
    """
    reasons: list[str] = [f"{REASON_CLASS}:{chosen}"] if only_class else []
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


# ----------------------------------------------------------------------------- mode without REVIEW
T_MODEL = 0.50  # a name no dictionary knows is accepted on the model's word from this probability on


def accept_without_review(reasons: list[str], probability: float, t_model: float = T_MODEL, tau: float = 0.25) -> bool:
    """MATCHED or UNMATCHED for a proposal that would otherwise go to REVIEW.

    Decided by what the reasons say about the name, not by the probability alone:
      the name belongs to another compound            -> no match, however sure the model is
      the name implies another formula or isomer      -> no match, however sure the model is
      the name states the fatty acids, the record is
      the whole lipid class                           -> no match, however sure the model is
      one of the isomers in the name has a record     -> match
      no dictionary knows the name                    -> match if P >= t_model
      one letter away from a dictionary name          -> the same, and only if there is one such name
      a dictionary connects the name only loosely     -> match if P >= tau
      everything else (the name fits this metabolite, but also another one, or the model is unsure) -> match
    Measured per reason in scripts/eval/eval_versions.py (yenilikler.md)."""
    kinds = {r.split(":")[0]: r for r in reasons}
    if kinds.keys() & {REASON_CONFLICT, REASON_CLASS, REASON_FORMULA, REASON_OTHER_ISOMER}:
        return False
    if REASON_TYPO in kinds:
        return "," not in kinds[REASON_TYPO] and probability >= t_model
    if REASON_RELATED in kinds:
        return probability >= tau
    if REASON_NO_EVIDENCE in kinds:
        return probability >= t_model
    return True
