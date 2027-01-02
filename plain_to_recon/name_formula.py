"""Formula check: does the formula that a name implies fit the metabolite the model chose?

The model sometimes drops a part of a name: "leucylglutamine" -> Leucyl-glycine, "phenylacetylcarnitine" ->
Acetylcarnitine. The tool gets only names, so the formula is worked out from the name itself (NameFormula.of):
known building blocks are taken off ("leucyl", "hydroxy", "glucuronide") until a compound of Recon3D is left, whose
formula is known. Example: 2-methoxyacetaminophen glucuronide = C6H8O6 + CH2O + acetaminophen.

A name with any part that is not in the lists below has no formula here (None) and is not checked. Parts that do not
change every compound in the same way are left out on purpose ("oxo", "carboxy", "deoxy"). Isomers have the same
formula; other_isomer finds the two kinds that the model confuses most.
"""

from __future__ import annotations

import re
from collections import defaultdict

from plain_to_recon.lipid_rules import chain_of
from plain_to_recon.name_evidence import _STEREO_RE, _spelling, name_key, stereo_free_key
from plain_to_recon.query_rules import clean_query
from plain_to_recon.recon_loader import ReconMetabolite

Formula = tuple[tuple[str, int], ...]  # sorted (element, count), the neutral compound


def atoms(text: str) -> dict[str, int]:
    """"C6H12O6" -> {"C": 6, ...}; "-H2" takes atoms away: "O-H2" is one O more and two H less."""
    out: dict[str, int] = defaultdict(int)
    for i, part in enumerate(text.split("-")):
        for element, n in re.findall(r"([A-Z][a-z]?)(\d*)", part):
            out[element] += (-1 if i else 1) * int(n or 1)
    return out


# What a block adds to the compound it is attached to (the H it replaces is already taken off)
_BEFORE = {
    # parts of proteins
    "glycyl": "C2H3NO", "alanyl": "C3H5NO", "valyl": "C5H9NO", "leucyl": "C6H11NO", "isoleucyl": "C6H11NO",
    "prolyl": "C5H7NO", "hydroxyprolyl": "C5H7NO2", "seryl": "C3H5NO2", "threonyl": "C4H7NO2", "cysteinyl": "C3H5NOS",
    "methionyl": "C5H9NOS", "phenylalanyl": "C9H9NO", "tyrosyl": "C9H9NO2", "tryptophyl": "C11H10N2O",
    "histidyl": "C6H7N3O", "histidinyl": "C6H7N3O", "lysyl": "C6H12N2O", "arginyl": "C6H12N4O", "aspartyl": "C4H5NO3",
    "asparaginyl": "C4H6N2O2", "glutamyl": "C5H7NO3", "glutaminyl": "C5H8N2O2", "pyroglutamyl": "C5H5NO2",
    # acids; those of the fatty acids come from lipid_rules.py
    "formyl": "CO", "acetyl": "C2H2O", "diacetyl": "C4H4O2", "propionyl": "C3H4O", "propanoyl": "C3H4O", "butyryl": "C4H6O",
    "butanoyl": "C4H6O", "isobutyryl": "C4H6O", "valeryl": "C5H8O", "pentanoyl": "C5H8O", "isovaleryl": "C5H8O",
    "tiglyl": "C5H6O", "tigloyl": "C5H6O", "crotonyl": "C4H4O", "malonyl": "C3H2O3", "succinyl": "C4H4O3",
    "glutaryl": "C5H6O3", "adipoyl": "C6H8O3", "pimeloyl": "C7H10O3", "suberoyl": "C8H12O3", "suberyl": "C8H12O3",
    "azelaoyl": "C9H14O3", "sebacoyl": "C10H16O3", "benzoyl": "C7H4O", "cinnamoyl": "C9H6O", "feruloyl": "C10H8O3",
    "phenylacetyl": "C8H6O", "lactoyl": "C3H4O2", "carbamoyl": "CHNO",
    # small groups
    "hydroxy": "O", "dihydroxy": "O2", "trihydroxy": "O3", "methoxy": "CH2O", "dimethoxy": "C2H4O2", "methyl": "CH2",
    "dimethyl": "C2H4", "trimethyl": "C3H6", "ethyl": "C2H4", "methylthio": "CH2S", "amino": "HN",
    "carboxymethyl": "C2H2O2", "carboxyethyl": "C3H4O2", "dicarboxyethyl": "C4H4O4", "phenyl": "C6H4", "benzyl": "C7H6",
    "dihydro": "H2", "tetrahydro": "H4", "dehydro": "-H2", "didehydro": "-H2", "nitro": "NO2-H", "chloro": "Cl-H", "bromo": "Br-H", "fluoro": "F-H", "iodo": "I-H",
    # sugars, phosphate, nucleotides
    "glucosyl": "C6H10O5", "galactosyl": "C6H10O5", "mannosyl": "C6H10O5", "ribosyl": "C5H8O4", "phospho": "HO3P",
    "glycerophospho": "C3H7O5P", "sulfo": "O3S", "adenylyl": "C10H12N5O6P", "guanylyl": "C10H12N5O7P",
    "cytidylyl": "C9H12N3O7P", "uridylyl": "C9H11N2O8P",
}
_AFTER = {
    "glucuronide": "C6H8O6", "sulfate": "O3S", "disulfate": "O6S2", "glucoside": "C6H10O5", "galactoside": "C6H10O5",
    "phosphate": "HO3P", "diphosphate": "H2O6P2", "bisphosphate": "H2O6P2", "triphosphate": "H3O9P3", "trisphosphate": "H3O9P3",
    "tetrakisphosphate": "H4O12P4", "pentakisphosphate": "H5O15P5", "hexakisphosphate": "H6O18P6",
    "methyl ester": "CH2", "ethyl ester": "C2H4", "sulfoxide": "O", "sulfone": "O2", "n-oxide": "O",
}
_NO_BASE = {"hydrogen", "alcohol", "salt", "acid"}
_LONGEST = max(map(len, _BEFORE)) + 12
_LOCANT = r"(?:\d+'*[a-z]?(?:alpha|beta)?|[nos]\d*|alpha|beta|gamma|delta|epsilon)"
_LOCANTS_RE = re.compile(rf"^(?:\(?{_LOCANT}(?:,\s*{_LOCANT})*\)?-)+")
_NOTE_RE = re.compile(r"(?:\s+[(\[][^()\[\]]*[)\]]|\s*\*+)$")  # "... (1)", "... (C20:2)", "... [2]", "*"
_PLACES_RE = re.compile(rf"\(\s*{_LOCANT}(?:(?:,|-|\s+or|\s+and)\s*{_LOCANT})*\s*\)-?")  # "(3alpha, 17alpha)", "(3'-5')-"


_CYCLIC_RE = re.compile(r"(\d)'?[,:-] ?(\d)'?[- ]?cycl")
_ALLO_RE = re.compile(r"(?<![a-z])allo(?=-|threo|isoleu)")


def other_isomer(query: str, names: list[str]) -> bool:
    """True if the name states another isomer than the names of the metabolite: "allo-threonine" for threonine,
    "2',3'-cyclic AMP" for 3',5'-cyclic AMP."""
    q, others = _spelling(query), [_spelling(n) for n in names]
    if _ALLO_RE.search(q) and not any(_ALLO_RE.search(n) for n in others):
        return True
    ring, known = _CYCLIC_RE.search(q), [m.groups() for n in others if (m := _CYCLIC_RE.search(n))]
    return bool(ring and known and ring.groups() not in known)


def _plus(a: Formula, text: str) -> Formula | None:
    out = defaultdict(int, dict(a))
    for element, n in atoms(text).items():
        out[element] += n
    return None if min(out.values()) < 0 else tuple(sorted((e, n) for e, n in out.items() if n))


class NameFormula:
    def __init__(self, metabolites: list[ReconMetabolite], synonyms: dict[str, list[str]] | None = None) -> None:
        self._of_id: dict[str, tuple[Formula, set[int]]] = {}  # base id -> (neutral formula, possible H counts)
        self._known: dict[str, set[Formula]] = defaultdict(set)
        for m in metabolites:
            if not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", m.formula or "") or re.search(r"R(?![a-z])|X(?![a-z])|FULL", m.formula):
                continue  # no formula, or that of a whole class
            have = atoms(m.formula)
            possible = {have["H"], have["H"] - m.charge}
            have["H"] -= m.charge
            f = tuple(sorted((e, n) for e, n in have.items() if n))
            self._of_id[m.base_id] = f, possible
            own = (m.name, m.clean_name)
            for n in (*own, *(synonyms or {}).get(m.base_id, [])):
                if n not in own and "coa" in m.name.lower() and not re.search("coa|coenzyme", n, re.I):
                    continue  # "propanoate" is no name of propanoyl-CoA
                for key in {name_key(n), stereo_free_key(n)}:
                    if len(key) > 3:
                        self._known[key].add(f)

        # "Orotidine 5'-phosphate" also tells the formula of orotidine, which Recon3D does not have
        more: dict[str, set[Formula]] = defaultdict(set)
        for m in metabolites:
            s = _spelling(m.clean_name)
            word = next((w for w in _AFTER if re.search(rf"[a-z]{{4}}[\s-]+(?:{_LOCANT}-?)?{w}$", s)), None)
            if word and m.base_id in self._of_id and "," not in s:
                rest = re.sub(rf"[\s-]+(?:{_LOCANT}-?)?{word}$", "", s)
                if f := _plus(self._of_id[m.base_id][0], "-" + _AFTER[word]):
                    more[name_key(rest)].add(f)
        self._known.update({key: f for key, f in more.items() if key not in self._known})

    def of(self, name: str, whole: bool = True) -> Formula | None:
        """The formula of the neutral compound, or None if a part of the name is unknown or can be read in two ways.
        whole=False: do not look up the whole name, only its parts (for tests)."""
        s = _spelling(clean_query(name))
        while (short := _NOTE_RE.sub("", s)) != s and short:
            s = short
        found = self._read(_STEREO_RE.sub("", _PLACES_RE.sub("", s)).strip(" -"), whole, 0)
        return next(iter(found)) if len(found) == 1 else None

    def _read(self, s: str, whole: bool, depth: int) -> set[Formula]:
        if not s or depth > 8:
            return set()
        if s in _NO_BASE:
            return set()
        if whole and (known := self._known.get(name_key(s)) or self._known.get(stereo_free_key(s))):
            return known
        out: set[Formula] = set()
        for word, adds in _AFTER.items():
            if s.endswith(word) and len(s) > len(word) and s[-len(word) - 1] in " -":
                rest = re.sub(rf"[\s-]+(?P<at>{_LOCANT}(?:,{_LOCANT})*-?)?$", "", s[:-len(word)])
                if word == "phosphate" and s[len(rest):].count(",") or (rest.endswith("ine") and not rest.endswith(("osine", "idine"))):
                    continue  # "3',5'-phosphate" is a ring; "aniline sulfate" is a salt
                out |= {f for r in self._read(rest, True, depth + 1) if (f := _plus(r, adds))}
        start = m.end() if (m := _LOCANTS_RE.match(s)) else 0
        opened = s[start:start + 1] == "("
        for end in range(start + 3, min(len(s), start + _LONGEST)):
            word = s[start:end]
            if opened:  # "3-(methylthio)acetaminophen", "S-(1,2-dicarboxyethyl)glutathione"
                if not word.endswith(")"):
                    continue
                word = _LOCANTS_RE.sub("", word[1:-1])
            rest = s[end:].lstrip(" -")
            if (s[:start].count(",") and not word.startswith(("di", "tri", "tetra"))) or (word == "hydroxy" and rest.startswith(("gly", "sn-gly"))):
                continue  # "3,4-hydroxyphenyl" means two; "2-hydroxy-glycero..." means a free place
            if word in ("amino", "methylthio") and re.search("ose|ribul|adenosine", rest):
                continue  # takes the place of an OH there
            if adds := _BEFORE.get(word) or self._fatty_acyl(word):
                out |= {f for r in self._read(rest, True, depth + 1) if (f := _plus(r, adds))}
        return out

    @staticmethod
    def _fatty_acyl(word: str) -> str | None:
        if not word.endswith("yl") or not (code := chain_of(word)):
            return None
        c, d = map(int, code.split(":"))
        return f"C{c}H{2 * c - 2 - 2 * d}O"

    def differs(self, name: str, base_id: str) -> bool:
        """True if the formula of the name is known and is not the one of this metabolite. A few H are left to the charge,
        which is not always right in Recon3D: one, and two more for each phosphate."""
        mine, have = self.of(name), self._of_id.get(base_id)
        if not mine or not have:
            return False
        a, b = dict(mine), dict(have[0])
        h = a.pop("H", 0)
        b.pop("H", None)
        return a != b or min(abs(h - x) for x in have[1]) > 1 + 2 * a.get("P", 0)
