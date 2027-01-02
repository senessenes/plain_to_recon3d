"""Rule-based query preprocessing for real-world metabolite names (applied in reconcile.Reconciler).

1. clean_query: removes annotation noise that real metabolomics tables add to names
   - damaged characters:         "2_3-..." -> "2,3-...", "2^-..." -> "2'-..." (input_filter.py)
   - instrument annotations:     "L-Glutamine _mz147.07608@RT1.688min" -> "L-Glutamine"
   - GC-MS derivatization:       "Glycine, 3TMS" -> "Glycine",
                                 "Butanoic acid, 4-[bis(trimethylsilyl)amino]-, trimethylsilyl ester"
                                     -> "4-aminobutanoic acid"
   - CAS-style inverted names produced by the above: "Acetic acid, hydroxy-" -> "hydroxyacetic acid"
   - amino-acid 3-letter peptides: "Leu-Leu", "H-Gly-Pro-OH" -> "Leucylleucine", "Glycylproline"
2. apply_stereo_default: when a name gives no D/L configuration and both enantiomers of a
   Recon3D metabolite are candidates (BiGG ids ...__L / ...__D), the biological default form
   (D for sugars and sugar acids/alcohols, otherwise L) receives the probability of both.

The rules were written after looking at errors on the MetaboLights set (results/deney_raporu.md 5c/5d), so gains
measured on that set are optimistic.
"""

from __future__ import annotations

import re

from plain_to_recon.input_filter import repair_symbols

# ---------------------------------------------------------------- instrument annotations
_MZ_RT_RE = re.compile(
    r"[\s_]*(?:m/?z|mz)\s*[:=]?\s*\d+(?:\.\d+)?(?:\s*@\s*RT\s*[:=]?\s*\d+(?:\.\d+)?\s*(?:min|s)?)?\s*$"
    r"|[\s_]*@?\s*\bRT\s*[:=]?\s*\d+(?:\.\d+)?\s*(?:min|s)?\s*$",
    re.IGNORECASE,
)

# ---------------------------------------------------------------- GC-MS derivatization
_DERIV_DETECT_RE = re.compile(r"trimethylsil|\d?\s*-?\bTMS\b|\d+TMS\b|TBDMS|\bMEOX\b|\bMeOX\b|methoxim", re.IGNORECASE)
_DERIV_SUBS: list[tuple[re.Pattern[str], str]] = [
    # substituents carrying the silyl group -> the free group
    (re.compile(r"\bbis-?\[\(trimethylsilyl\)oxy\]|\bbis-?\(trimethylsil(?:yl)?oxy\)", re.I), "dihydroxy"),
    (re.compile(r"\btris-?\[\(trimethylsilyl\)oxy\]|\btris-?\(trimethylsil(?:yl)?oxy\)", re.I), "trihydroxy"),
    (re.compile(r"\[?\(trimethylsilyl\)oxy\]?|trimethylsil(?:yl)?oxy", re.I), "hydroxy"),
    (re.compile(r"\[?(?:bis|tris)?\(trimethylsilyl\)amino\]?|\[?(?:bis|tris)?\(trimethylsilyl\)imino\]?", re.I), "amino"),
    # silyl esters / ethers
    (re.compile(r",?\s*(?:mono|bis|tris|tetrakis|pentakis|hexakis)?\s*-?\(?trimethylsilyl\)?\s*(?:ester|ether)s?\b", re.I), ""),
    # remaining N/O-silyl locants: "N,1-bis(trimethylsilyl)-", "O-trimethylsilyl-", "(trimethylsilyl)"
    (re.compile(r"(?:[NOSnos\d,']+-)?(?:mono|bis|tris|tetrakis|pentakis|hexakis)?(?:-?[NOS]-)?-?\(?trimethylsilyl\)?-?", re.I), ""),
    # shorthand tags: "2TMS", "3 TMS", "tri-TMS", "(1MEOX)", "TMS derivative", "TBDMS", "methoxime"
    (re.compile(r",?\s*\(?\b(?:\d+|mono|di|tri|tetra|penta|bis|tris)?\s*-?\s*(?:TMS|TBDMS|TBS|MEOX|MeOX|MOX)\b\)?(?:[\s-]*(?:derivative|deriv\.?|ether|ester))?", re.I), ""),
    (re.compile(r",?\s*\(?\b(?:\d+\s*)?methoxim(?:e|ated)?\b\)?", re.I), ""),
]
# "Parent, substituent-" or "Parent, substituent-, dl-" -> "dl-substituentparent"
_CAS_INVERTED_RE = re.compile(
    r"^(?P<parent>(?:[^,]|(?<=\d),(?=\d))+?),\s*(?P<subs>(?:[^,]|(?<=\d),(?=\d))+?)(?:-|(?<=o)|(?<=y)|(?<=yl)|(?<=ene))\s*(?:,\s*(?P<stereo>dl|d|l|\(?[RS]\)?)-?)?\s*$",
    re.IGNORECASE,
)

# ---------------------------------------------------------------- peptides
_AA3 = {
    "ala": ("alanyl", "alanine"), "arg": ("arginyl", "arginine"), "asn": ("asparaginyl", "asparagine"),
    "asp": ("aspartyl", "aspartate"), "cys": ("cysteinyl", "cysteine"), "gln": ("glutaminyl", "glutamine"),
    "glu": ("glutamyl", "glutamate"), "gly": ("glycyl", "glycine"), "his": ("histidyl", "histidine"),
    "ile": ("isoleucyl", "isoleucine"), "leu": ("leucyl", "leucine"), "lys": ("lysyl", "lysine"),
    "met": ("methionyl", "methionine"), "phe": ("phenylalanyl", "phenylalanine"), "pro": ("prolyl", "proline"),
    "ser": ("seryl", "serine"), "thr": ("threonyl", "threonine"), "trp": ("tryptophyl", "tryptophan"),
    "tyr": ("tyrosyl", "tyrosine"), "val": ("valyl", "valine"),
}
_AA = "|".join(_AA3)
_PEPTIDE_RE = re.compile(rf"^(?:H-)?((?:{_AA})(?:-(?:{_AA})){{1,2}})(?:-OH)?$", re.IGNORECASE)


def _strip_derivatization(s: str) -> str:
    for pat, repl in _DERIV_SUBS:
        s = pat.sub(repl, s)
    s = re.sub(r"\s*,\s*,", ",", s)
    s = re.sub(r"[\s,]+$", "", s).strip()
    s = re.sub(r"\((hydroxy|amino)\)", r"\1", s)
    m = _CAS_INVERTED_RE.match(s)
    if m and m.group("subs").strip():
        subs = m.group("subs").strip(" -")
        parent = m.group("parent").strip()
        stereo = (m.group("stereo") or "").strip()
        if parent[:1].isdigit():
            joined = f"{subs}-{parent}"
        else:
            joined = subs + (parent[0].lower() + parent[1:] if parent[1:2].islower() else parent)
        s = (f"{stereo}-" if stereo else "") + joined
    return s.strip(" -,")


def clean_query(name: str) -> str:
    """Normalized-for-matching form of a raw metabolite name (falls back to the input)."""
    raw = (name or "").strip()
    s = repair_symbols(re.sub(r"^[*#]+\s*", "", raw))
    s = _MZ_RT_RE.sub("", s).strip(" _")
    if _DERIV_DETECT_RE.search(s):
        s = _strip_derivatization(s)
    m = _PEPTIDE_RE.match(s)
    if m:
        parts = [p.lower() for p in m.group(1).split("-")]
        s = "".join(_AA3[p][0] for p in parts[:-1]) + _AA3[parts[-1]][1]
        s = s[0].upper() + s[1:]
    return s if len(s) >= 2 else raw


# ---------------------------------------------------------------- stereo default
_EXPLICIT_CONFIG_RE = re.compile(
    r"(?<![A-Za-z0-9])(?:[DL]|\(\d*[RS]\)|[RS])(?=-)|\(\d*[RS](?:,\d*[RS])*\)", re.IGNORECASE
)
_SUGAR_RE = re.compile(r"(?:ose|itol|onate|onic acid|uronate|osamine|ulose|onolactone)\b", re.IGNORECASE)


def has_explicit_dl(query: str) -> bool:
    """True if the name fixes the configuration (D-, L-, (S)-, R-, ...). "DL-" counts as unspecified."""
    return bool(_EXPLICIT_CONFIG_RE.search(query or ""))


def apply_stereo_default(
    query: str, cands: list[tuple[str, float]], names: dict[str, str]
) -> list[tuple[str, float]]:
    """Move the probability of an unrequested enantiomer (__L/__D) onto the biological default."""
    if not cands or has_explicit_dl(query):
        return cands
    probs = dict(cands)
    groups: dict[str, dict[str, str]] = {}
    for bid, _ in cands:
        m = re.match(r"^(.+)__([LD])$", bid)
        if m:
            groups.setdefault(m.group(1), {})[m.group(2)] = bid
    changed = False
    for stem, forms in groups.items():
        if "L" not in forms or "D" not in forms:
            continue
        default = "D" if _SUGAR_RE.search(names.get(forms["D"], "")) else "L"
        other = "L" if default == "D" else "D"
        probs[forms[default]] += probs[forms[other]]
        probs[forms[other]] = 0.0
        changed = True
    if not changed:
        return cands
    return sorted(probs.items(), key=lambda x: -x[1])


# ---------------------------------------------------------------- candidate lists
# Untargeted MS annotations often put every compound that fits a feature in one cell:
# "Thalidomide;Thymidine;Telbivudine", "L-Methionine|5,6-Dihydroxyindole|Penicillamine".
CANDIDATE_LIST_RE = re.compile(r"[^;|]{2,}\s*[;|]\s*[^;|]{2,}")


def split_candidate_list(name: str) -> list[str]:
    """The distinct names of an "A;B;C" / "A|B|C" cell, or [] if the cell is a single name."""
    if not name or not CANDIDATE_LIST_RE.search(name):
        return []
    parts, seen = [], set()
    for part in re.split(r"\s*[;|]\s*", name):
        part = part.strip()
        key = part.lower()
        if len(part) >= 2 and key not in seen:
            seen.add(key)
            parts.append(part)
    return parts if len(parts) >= 2 else []

