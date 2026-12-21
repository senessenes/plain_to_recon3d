"""Chemical name normalization and rule-based variant expansion (Stage 1 Measure #1)."""

from __future__ import annotations

import re
import unicodedata

# Opaque numeric BiGG IDs (HC01406, CE4790, M01389, C04805) carry no lexical meaning.
# Single definition, also used by recon_loader.format_candidate_text.
OPAQUE_ID_RE = re.compile(r"^(?:HC|CE|M|C)\d+$", re.IGNORECASE)

# Greek letter replacements
_GREEK_MAP = {
    "α": "alpha",
    "β": "beta",
    "γ": "gamma",
    "δ": "delta",
    "ε": "epsilon",
    "ω": "omega",
    "Δ": "delta",
    "Α": "alpha",
    "Β": "beta",
}

# Bidirectional fatty acid / acyl stem equivalences: (iupac_stem, trivial_stem, lipid_code)
_FATTY_ACID_EQUIVS: list[tuple[str, str, str]] = [
    ("hexadecan", "palmit", "c16:0"),
    ("hexadecen", "palmitole", "c16:1"),
    ("octadecan", "stear", "c18:0"),
    ("octadecen", "ole", "c18:1"),
    ("octadecadien", "linole", "c18:2"),
    ("octadecatrien", "linolen", "c18:3"),
    ("tetradecan", "myrist", "c14:0"),
    ("tetradecen", "myristole", "c14:1"),
    ("dodecan", "laur", "c12:0"),
    ("decan", "capr", "c10:0"),
    ("octan", "capryl", "c8:0"),
    ("hexan", "capro", "c6:0"),
    ("butan", "butyr", "c4:0"),
    ("eicosatetraen", "arachidon", "c20:4"),
    ("eicosapentaen", "timnodon", "c20:5"),
    ("docosahexaen", "cervon", "c22:6"),
    ("eicosan", "arachid", "c20:0"),
    ("docosan", "behen", "c22:0"),
    ("tetracosan", "lignocer", "c24:0"),
]

# General chemical phrase equivalences (bidirectional pairs)
_PHRASE_EQUIVS: list[tuple[str, str]] = [
    ("coenzyme a", "coa"),
    ("pyrophosphate", "diphosphate"),
    ("biphosphate", "bisphosphate"),
    ("sulphate", "sulfate"),
    ("alpha ketoglutarate", "2 oxoglutarate"),
    ("alpha ketoglutaric acid", "2 oxoglutarate"),
    ("2 ketoglutarate", "2 oxoglutarate"),
    ("keto", "oxo"),
    ("vitamin c", "ascorbate"),
    ("ascorbic acid", "ascorbate"),
    ("vitamin b3", "nicotinamide"),
    ("niacinamide", "nicotinamide"),
    ("niacin", "nicotinate"),
    ("glutamic acid", "glutamate"),
    ("aspartic acid", "aspartate"),
    ("acetic acid", "acetate"),
    ("lactic acid", "lactate"),
    ("pyruvic acid", "pyruvate"),
    ("citric acid", "citrate"),
    ("succinic acid", "succinate"),
    ("fumaric acid", "fumarate"),
    ("malic acid", "malate"),
    ("formic acid", "formate"),
    ("uric acid", "urate"),
    ("oxalic acid", "oxalate"),
    ("folic acid", "folate"),
    ("palmitic acid", "palmitate"),
    ("stearic acid", "stearate"),
    ("oleic acid", "oleate"),
    ("linoleic acid", "linoleate"),
    ("arachidonic acid", "arachidonate"),
    ("phosphatidylcholine", "pc"),
    ("phosphatidylethanolamine", "pe"),
    ("phosphatidylserine", "ps"),
    ("phosphatidylinositol", "pi"),
    ("sphingomyelin", "sm"),
]

# Leading/inline stereochemistry tokens to optionally strip for a fallback variant
_STEREO_RE = re.compile(
    r"(?:^|\s)(?:d|l|dl|r|s|rs|cis|trans|e|z|alpha|beta|\d+[rs])(?=\s)",
    re.IGNORECASE,
)

# Salt / counter-ion prefixes/suffixes
_SALT_RE = re.compile(
    r"\b(?:sodium|potassium|calcium|magnesium|lithium|ammonium|hydrochloride|hcl|disodium|monosodium)\b",
    re.IGNORECASE,
)


def normalize_text(text: str) -> str:
    """Normalize a compound name into a clean, space-separated lowercase form."""
    if not text:
        return ""
    s = unicodedata.normalize("NFKC", text)
    for g, repl in _GREEK_MAP.items():
        s = s.replace(g, f" {repl} ")
    s = s.lower()

    # Split glued suffixes like "c16:0coa" -> "c16:0 coa" or "hexadecanoylcoa" -> "hexadecanoyl coa"
    s = re.sub(r"(?<=[a-z0-9])coa\b", " coa", s)
    # Replace punctuation/separators with spaces, but keep colons inside lipid carbon
    # notation like 16:0 or c18:1 (a colon not between two digits is a separator)
    s = re.sub(r"[^a-z0-9:]+", " ", s)
    s = re.sub(r"(?<!\d):|:(?!\d)", " ", s)
    s = re.sub(r"\s+", " ", s).strip()
    return s


def _apply_acid_ate_toggle(norm: str) -> list[str]:
    """Generate -ic acid <-> -ate variants."""
    out: list[str] = []
    if norm.endswith("ic acid"):
        out.append(norm[: -len("ic acid")] + "ate")
    elif norm.endswith("ate") and len(norm) > 5 and not norm.endswith("phosphate") and not norm.endswith("sulfate"):
        out.append(norm[:-3] + "ic acid")
    return out


def expand_variants(raw_name: str, bigg_id: str | None = None, max_variants: int = 12) -> list[str]:
    """Generate normalized high-confidence chemical name variants (Stage 1 Measure #1)."""
    base = normalize_text(raw_name)
    if not base:
        return [normalize_text(bigg_id)] if bigg_id else []

    seen: dict[str, None] = {base: None}

    def add(v: str) -> None:
        v = re.sub(r"\s+", " ", v).strip()
        if v and v not in seen and len(seen) < max_variants:
            seen[v] = None

    # 0. Add variant with parenthetical lipid/note tags stripped, e.g. "Hexadecanoate (n-C16:0)" -> "hexadecanoate"
    if "(" in raw_name and ")" in raw_name:
        no_parens = normalize_text(re.sub(r"\([^)]*\)", " ", raw_name))
        if no_parens and len(no_parens) >= 4:
            add(no_parens)

    # 1. Strip salt counter-ions if present
    no_salt = _SALT_RE.sub(" ", base)
    if no_salt != base:
        add(no_salt)

    # 2. Apply -ic acid <-> -ate on current variants
    for v in list(seen):
        for alt in _apply_acid_ate_toggle(v):
            add(alt)

    # 3. Apply phrase equivalences (CoA <-> coenzyme a, keto <-> oxo, etc.)
    for v in list(seen):
        for a, b in _PHRASE_EQUIVS:
            if re.search(rf"\b{re.escape(a)}\b", v):
                add(re.sub(rf"\b{re.escape(a)}\b", b, v))
            elif re.search(rf"\b{re.escape(b)}\b", v) and len(b) >= 3:
                add(re.sub(rf"\b{re.escape(b)}\b", a, v))

    # 4. Apply fatty acid stem equivalences with strict word-start boundaries
    #    (prevents "ole" matching inside "linole" or "palmit" matching inside "palmito-dienoyl")
    for v in list(seen):
        for iupac, trivial, code in _FATTY_ACID_EQUIVS:
            # The linking "o" of -oate/-oic is consumed so that hexadecanoate -> palmitate and
            # hexadecanoic -> palmitic (not "palmitoate"); -oyl keeps it (hexadecanoyl -> palmitoyl).
            iupac_pat = re.compile(
                rf"\b{re.escape(iupac)}(?:o(?=(?:ate|ic)\b)|(?=(?:oyl|al|ol)\b))"
            )
            triv_pat = re.compile(rf"\b{re.escape(trivial)}(?=(?:ate|ic|oyl|o|al|ol)\b)")

            if iupac_pat.search(v):
                add(iupac_pat.sub(trivial, v))
                # Only add bare lipid shorthand (e.g. "c16:0 coa") for unsubstituted fatty acyls
                if re.fullmatch(rf"(?:l |d )?{re.escape(iupac)}oyl (?:coa|coenzyme a)", v):
                    add(f"{code} coa")
                elif re.fullmatch(rf"(?:l |d )?{re.escape(iupac)}oyl ?carnitine", v):
                    add(f"{code} carnitine")
                elif re.fullmatch(rf"{re.escape(iupac)}(?:oate|oic acid)", v):
                    add(code)
            elif triv_pat.search(v):
                # Map trivial suffix -> IUPAC suffix cleanly: palmitate -> hexadecanoate, palmitoyl -> hexadecanoyl
                def _to_iupac(m: re.Match[str]) -> str:
                    after = v[m.end() :]
                    if after.startswith(("ate", "ic")):
                        return iupac + "o"
                    return iupac

                add(triv_pat.sub(_to_iupac, v))
                if re.fullmatch(rf"(?:l |d )?{re.escape(trivial)}oyl (?:coa|coenzyme a)", v):
                    add(f"{code} coa")
                elif re.fullmatch(rf"(?:l |d )?{re.escape(trivial)}oyl ?carnitine", v):
                    add(f"{code} carnitine")
                elif re.fullmatch(rf"{re.escape(trivial)}(?:ate|ic acid)", v):
                    add(code)
            elif re.search(rf"\b{re.escape(code)}\b", v):
                if "coa" in v or "coenzyme a" in v:
                    add(re.sub(rf"\b{re.escape(code)}\b", trivial + "oyl", v))
                    add(re.sub(rf"\b{re.escape(code)}\b", iupac + "oyl", v))
                else:
                    add(re.sub(rf"\b{re.escape(code)}\b", trivial + "ate", v))
                    add(re.sub(rf"\b{re.escape(code)}\b", iupac + "oate", v))

    # 5. CoA <-> coenzyme a again on newly created fatty acid variants
    for v in list(seen):
        if "coenzyme a" in v:
            add(v.replace("coenzyme a", "coa"))
        elif re.search(r"\bcoa\b", v):
            add(re.sub(r"\bcoa\b", "coenzyme a", v))

    # 6. Stereochemistry-stripped fallback (e.g. "d glucose" -> "glucose")
    no_stereo = _STEREO_RE.sub(" ", base)
    if no_stereo != base and len(no_stereo.strip()) >= 4:
        add(no_stereo)

    # 7. Include BiGG ID itself as a variant (great for ATP, NADH, G6P, H2O, CO2)
    #    Opaque numeric IDs (HC01406, CE4790, M01389, C04805) carry no lexical meaning and are
    #    skipped, using the same rule as recon_loader.format_candidate_text.
    if bigg_id and not OPAQUE_ID_RE.match(bigg_id):
        norm_id = normalize_text(bigg_id)
        if norm_id:
            add(norm_id)

    return list(seen.keys())
