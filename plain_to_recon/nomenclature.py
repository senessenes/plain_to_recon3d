"""Rule-generated full names for Recon3D metabolites that Recon3D names only by abbreviation.

Recon3D calls most nucleotides just "ATP", "DGDP", "CAMP", "DTMP"; without the ChEBI layer a
query such as "Adenosine triphosphate" or "Deoxyguanosine diphosphate" has nothing to match.
These names are produced from standard nomenclature (nucleoside + 5'-mono/di/triphosphate,
-ylic acid, 3',5'-cyclic phosphate), not from any test data, and are added to the Stage 1
variant table for every ChEBI regime (prefilter.ReconPrefilter).
"""

from __future__ import annotations

import re

_NUCLEOSIDE = {
    "A": ("adenosine", "adenylic acid", "adenylate"),
    "G": ("guanosine", "guanylic acid", "guanylate"),
    "C": ("cytidine", "cytidylic acid", "cytidylate"),
    "U": ("uridine", "uridylic acid", "uridylate"),
    "I": ("inosine", "inosinic acid", "inosinate"),
    "X": ("xanthosine", "xanthylic acid", "xanthylate"),
    "T": ("thymidine", "thymidylic acid", "thymidylate"),
}
_COUNT = {"M": "mono", "D": "di", "T": "tri"}
_ABBREV_RE = re.compile(r"^(?P<cyc>C(?=[AGCUIT]MP$))?(?P<deoxy>D)?(?P<base>[AGCUITX])(?P<n>[MDT])P$")


def nucleotide_names(abbrev: str) -> list[str]:
    """Full names for a nucleotide abbreviation (ATP, DGDP, CAMP, DTMP ...); [] if not one."""
    code = abbrev.replace(" ", "").upper()
    m = _ABBREV_RE.match(code)
    if not m:
        return []
    nuc, acid, ate = _NUCLEOSIDE[m.group("base")]
    count = _COUNT[m.group("n")]
    out: list[str] = []
    if m.group("cyc"):
        for n in (nuc,):
            out += [
                f"{n} 3',5'-cyclic phosphate",
                f"{n} 3',5'-cyclic monophosphate",
                f"{n} cyclic monophosphate",
                f"cyclic {n} monophosphate",
                f"cyclic {m.group('base')}MP",
                f"3',5'-cyclic {m.group('base')}MP",
            ]
        return out

    deoxy = bool(m.group("deoxy")) or m.group("base") == "T"
    if deoxy and m.group("base") != "T":
        stems = [f"deoxy{nuc}", f"2'-deoxy{nuc}"]
        acids = [f"deoxy{acid}", f"2'-deoxy{acid}", f"deoxy{ate}"]
    elif m.group("base") == "T":
        stems = [nuc, f"deoxy{nuc}", f"2'-deoxy{nuc}"]
        acids = [acid, ate]
    else:
        stems = [nuc]
        acids = [acid, ate]
    for s in stems:
        out += [f"{s} {count}phosphate", f"{s} 5'-{count}phosphate"]
        if count == "mono":
            out += [f"{s} phosphate", f"{s} 5'-phosphate"]
    if count == "mono":
        out += acids
        if not m.group("deoxy"):
            out.append(f"5'-{acids[0]}")  # "5'-deoxy..." would mean a different compound
    # short forms with explicit "d" for deoxy, e.g. "dGDP"
    if m.group("deoxy"):
        short = f"{m.group('base')}{m.group('n')}P"
        out += [f"d{short}", f"deoxy-{short}", f"2'-deoxy-{short}"]
        if count == "mono":
            out.append(f"2'-deoxy-5'-{acid}")
    return out


# Recon3D names that are only a vowel-less abbreviation, with no ChEBI link to any other name.
# Each was read from the id and checked against the Recon3D formula.
_ABBREVIATED = {
    "crtsl": ["cortisol"],  # C21H30O5
    "11docrtsl": ["11-deoxycortisol"],  # C21H30O4
    "aldstrn": ["aldosterone"],  # C21H28O5
    "prgstrn": ["progesterone"],  # C21H30O2
    "tststerone": ["testosterone"],  # C19H28O2
    "tststerones": ["testosterone sulfate"],  # C19H27O5S
    "andrstrn": ["androsterone"],  # C19H30O2
    "melatn": ["melatonin"],  # C13H16N2O2
    "6hoxmelatn": ["6-hydroxymelatonin"],  # C13H16N2O3
    "biocyt": ["biocytin"],  # C16H28N4O4S
}


def builtin_synonyms(clean_name: str) -> list[str]:
    """Rule-generated synonyms for a Recon3D clean name (nucleotides and abbreviated names)."""
    key = re.sub(r"\s+c$", "", clean_name.strip()).lower()
    return nucleotide_names(clean_name) + _ABBREVIATED.get(key, [])
