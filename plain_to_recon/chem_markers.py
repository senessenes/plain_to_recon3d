"""Chemical class & functional group marker extraction with reward/penalty scoring."""

from __future__ import annotations

import re
from dataclasses import dataclass

from plain_to_recon.chem_normalizer import normalize_text

# Tier 1: Major chemical class / conjugation / backbone markers
# Mismatch here almost certainly means a different chemical species (e.g., CoA vs free acid,
# carnitine vs CoA, phosphate vs non-phosphate, sulfate vs unsulfated, glucuronide, etc.).
_TIER1_PATTERNS: dict[str, re.Pattern[str]] = {
    "coa": re.compile(r"\b(?:coa|coenzyme\s+a|coash)\b|coa$"),
    "carnitine": re.compile(r"carnitine\b"),
    "glucuronide": re.compile(r"glucuronid|glucuronat"),
    "sulfate": re.compile(r"sulfat|sulphat|\bsulfo"),
    "glutathione": re.compile(r"glutathion|\bgsh\b|\bgssg\b"),
    "taurine": re.compile(r"taurin|\btauro"),
    "triphosphate": re.compile(
        r"triphosphat|\b(?:d?atp|d?gtp|d?ctp|d?utp|d?ttp|itp)\b"
    ),
    "diphosphate": re.compile(
        r"(?:di|pyro)phosphat|\b(?:d?adp|d?gdp|d?cdp|d?udp|d?tdp|idp)\b|\b(?:udp|cdp|gdp|adp)(?=[a-z]{4,})"
    ),
    "bisphosphate": re.compile(r"(?:bis|bi)phosphat"),
    "phosphatidylcholine": re.compile(r"phosphatidylcholin|\bpc\b"),
    "phosphatidylethanolamine": re.compile(r"phosphatidylethanolamin|\bpe\b"),
    "phosphatidylserine": re.compile(r"phosphatidylserin|\bps\b"),
    "phosphatidylinositol": re.compile(r"phosphatidylinositol|\bpi\b"),
    "sphingomyelin": re.compile(r"sphingomyelin|\bsm\b"),
    "ceramide": re.compile(r"ceramid|\bcer\b"),
    "lysophospholipid": re.compile(r"\blyso"),
    "cholesterol": re.compile(r"cholest"),
    "heparan": re.compile(r"heparan"),
    "chondroitin": re.compile(r"chondroitin"),
    "keratan": re.compile(r"keratan"),
    "nadp": re.compile(
        r"\bnadph?\b|nicotinamide\s+adenine\s+dinucleotide\s+phosphate"
    ),
    "nad": re.compile(
        r"\bnadh?\b|nicotinamide\s+adenine\s+dinucleotide(?!\s+phosphate)"
    ),
    "fad": re.compile(r"\bfadh?2?\b|flavin\s+adenine\s+dinucleotide"),
    "reduced": re.compile(r"\b(?:reduced|nadh|nadph|fadh2|fadh)\b"),
}

# Monophosphate pattern checked only if higher phosphate markers are absent
_MONOPHOSPHATE_RE = re.compile(
    r"phosphat|\bphospho|\b(?:d?amp|d?gmp|d?cmp|d?ump|d?tmp|imp|g6p|f6p|g1p)\b"
    # nucleotide acid names: adenylic acid / adenylate, inosinic acid, thymidylate ...
    r"|(?:adenyl|guanyl|cytidyl|uridyl|xanthyl|thymidyl)(?:ic\b|ate\b)|\binosin(?:ic|ate)\b"
)

# Tier 2: Functional group / structural modification markers
_TIER2_PATTERNS: dict[str, re.Pattern[str]] = {
    "hydroxy": re.compile(r"hydrox|dihyoxy"),  # includes Recon3D's 'dihyoxy' typo
    "oxo_keto": re.compile(r"\boxo|oxo|\bketo|keto"),
    # "deoxy" also from deoxynucleotide abbreviations (dGDP, DATP); thymidine ones are left out
    # because Recon3D names thymidine nucleotides only as DTMP/DTDP/DTTP.
    "deoxy": re.compile(r"deoxy|\bd[agcui][mdt]p\b"),
    "amino": re.compile(r"amino"),
    "methyl": re.compile(r"methyl"),
    "acetyl": re.compile(r"acetyl"),
    "formyl": re.compile(r"formyl"),
    "carboxy": re.compile(r"carbox"),
    "aldehyde": re.compile(r"aldehyd"),
    "ester": re.compile(r"\bester\b"),
    "thio": re.compile(r"\bthio|mercapto|sulfanyl"),
    "dihydro_tetrahydro": re.compile(r"(?:di|tetra)hydro(?!xy)"),
    "halo": re.compile(r"chloro|fluoro|bromo|iodo"),
    "degradation_precursor": re.compile(r"\b(?:degradation|precursor)\b"),
}


@dataclass(frozen=True)
class MarkerScore:
    adjustment: float
    matched_tier1: tuple[str, ...]
    mismatched_tier1: tuple[str, ...]
    matched_tier2: tuple[str, ...]
    mismatched_tier2: tuple[str, ...]


def extract_markers(name: str, bigg_id: str | None = None) -> tuple[frozenset[str], frozenset[str]]:
    """Extract (tier1_markers, tier2_markers) from a compound name (and optional BiGG ID)."""
    text = normalize_text(name)
    if bigg_id:
        text = f"{text} {normalize_text(bigg_id)}"

    t1: set[str] = set()
    for label, pat in _TIER1_PATTERNS.items():
        if pat.search(text):
            t1.add(label)

    # Distinguish monophosphate from di/tri/bis-phosphate and NADP/phosphatidyl
    higher_phos = {"triphosphate", "diphosphate", "bisphosphate"}
    phospholipid_or_nadp = {
        "phosphatidylcholine",
        "phosphatidylethanolamine",
        "phosphatidylserine",
        "phosphatidylinositol",
        "nadp",
    }
    if not (t1 & higher_phos) and not (t1 & phospholipid_or_nadp):
        if _MONOPHOSPHATE_RE.search(text):
            t1.add("monophosphate")

    t2: set[str] = set()
    for label, pat in _TIER2_PATTERNS.items():
        if pat.search(text):
            t2.add(label)

    return frozenset(t1), frozenset(t2)


def score_marker_compatibility(
    query_markers: tuple[frozenset[str], frozenset[str]],
    cand_markers: tuple[frozenset[str], frozenset[str]],
    *,
    tier1_reward: float = 0.12,
    tier1_penalty: float = 0.28,
    tier2_reward: float = 0.06,
    tier2_penalty: float = 0.14,
    max_reward: float = 0.30,
    max_penalty: float = 0.80,
) -> MarkerScore:
    """Compute reward for matching chemical class markers and severe penalty for mismatches."""
    q1, q2 = query_markers
    c1, c2 = cand_markers

    m1 = tuple(sorted(q1 & c1))
    x1 = tuple(sorted(q1 ^ c1))
    m2 = tuple(sorted(q2 & c2))
    x2 = tuple(sorted(q2 ^ c2))

    reward = min(max_reward, len(m1) * tier1_reward + len(m2) * tier2_reward)
    penalty = min(max_penalty, len(x1) * tier1_penalty + len(x2) * tier2_penalty)

    return MarkerScore(
        adjustment=reward - penalty,
        matched_tier1=m1,
        mismatched_tier1=x1,
        matched_tier2=m2,
        mismatched_tier2=x2,
    )
