"""Independent name evidence for a proposed match (used by reconcile.py before accepting it).

The Cross-Encoder ranks similar names, so it can be confident about a *similar* compound:
"Lys-Glu" -> Lys-Glu-Glu, "2-Mercaptoethanol" -> cysteamine. This module asks a different
question: is the written name actually a known name of the proposed metabolite, or a known name
of something else? Two dictionaries answer it:
  * the names of the Recon3D metabolites (Recon3D name, built-in nomenclature, linked ChEBI names)
  * every English ChEBI name (data/chebi_names.tsv.gz), including compounds outside Recon3D

Verdicts of NameEvidence.check(query, base_id):
  exact      the name is a name of this metabolite, and of no other one
  stereo     same name once stereo descriptors are dropped, and the descriptors do not disagree
  ambiguous  the name fits this metabolite and at least one other Recon3D metabolite
  conflict   the name belongs to a different compound (or to the other stereoisomer)
  none       the name is in neither dictionary
Only `exact` and `stereo` allow AUTO.

Comparison keys keep everything that distinguishes compounds (locants, chain lengths, Greek
letters, D/L, R/S) and ignore only spelling: case, punctuation, acid/-ate, salts, charges.
"""

from __future__ import annotations

import gzip
import json
import re
import unicodedata
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from plain_to_recon.nomenclature import builtin_synonyms
from plain_to_recon.paths import ROOT
from plain_to_recon.query_rules import clean_query
from plain_to_recon.recon_loader import ReconMetabolite
from plain_to_recon.review_policy import heavy_formula
from plain_to_recon.wrong_links import WRONG_CHEBI, WRONG_NAMES

CHEBI_NAMES = ROOT / "data" / "chebi_names.tsv.gz"

EXACT, STEREO, AMBIGUOUS, CONFLICT, NO_EVIDENCE = "exact", "stereo", "ambiguous", "conflict", "none"
SUPPORTED = frozenset({EXACT, STEREO})
# Shorter names are mostly abbreviations with several meanings ("CA": calcium / cholic acid);
# they may confirm the model's choice but never replace it.
MIN_LOOKUP_KEY = 5
MAX_NAME = 150

_GREEK = str.maketrans({
    "α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "Δ": "delta", "ε": "epsilon", "ω": "omega",
    "′": "'", "’": "'", "‐": "-", "‑": "-", "–": "-", "−": "-",
})
_SPELLING = (("sulph", "sulf"), ("coenzyme a", "coa"), ("pyrophosph", "diphosph"), ("biphosph", "bisphosph"),
             ("monophosph", "phosph"))
_CHARGE_RE = re.compile(r"\(\d*[+-]\)|\b(?:di|tri|tetra)?anion\b|\bzwitterion\b|\bion\b")
_SALT_RE = re.compile(r"\b(?:mono|di|tri)?(?:sodium|potassium|ammonium)\s+salt\b|\b(?:mono|di)?hydrochloride\b|\b(?:mono|di)?hydrate\b")
# The usual tautomer is often written out: "1H-indole-3-acetic acid", "9H-xanthine"
_TAUTOMER_RE = re.compile(r"(?<![a-z0-9])(?:1h-(?=indol|imidazol|pyrrol|pyrazol)|9h-(?=purin|xanthin|guanin|adenin))")
_SHORT_GREEK_RE = re.compile(r"(?<=\d)([ab])(?=-)")
_STEREO_RE = re.compile(
    r"\((?:[+-]|±|\+/-)\)-?"
    r"|(?<![a-z0-9'])(?:\((?:\d*'?[rsez],?)+\)|dl|d|l|r|s|e|z|cis|trans|rac|meso)(?=[-\s])"
)
# Recon3D naming artefacts: "Hexanoate (n-C6:0)", "Ceramide (homo sapiens)", "Estriol c", "Creatine cytosol"
_RECON_NOISE_RES = (
    re.compile(r"\s*\([^()]*c\d+:\d+[^)]*\)(?:\s*n-\d+)?$", re.I),
    re.compile(r"\s*\((?:homo sapiens)?\s*\)", re.I),
    re.compile(r"\s+(?:c|cytosol)$"),
)
_GLUTATHIONE_RE = re.compile(r"^(?P<l>l-)?glutathione[\s,(-]+(?P<state>oxidi[sz]ed|reduced)\)?(?P<rest>.*)$", re.I)
_PAREN_RE = re.compile(r"^(?P<main>.+?)\s*\((?P<note>[^()]+)\)$")
_CHAIN_LENGTH_RE = re.compile(r"^C?\d+(?::\d+)?(?:[\s-]?(?:n-?\d+|DC|OH))?$", re.I)  # "(C4-DC)", "(16:0)"
_HARMLESS_NOTE_RE = re.compile(r"^(?:vitamin\s+[a-z]\d*|(?:hydrate|anhydrous))$", re.I)
_OPPOSITE = {"d": "l", "l": "d", "r": "s", "s": "r", "e": "z", "z": "e", "cis": "trans", "trans": "cis", "+": "-", "-": "+"}
_LIPID_SHORTHAND_RE = re.compile(r"[a-z]{0,6}[\s(-]*[cdtmop]?-?\d+:\d", re.I)  # "C24:0", "SM(d18:1/16:0)", "CE 18:1"
# A name that says which fatty acids the lipid has: "ceramide (d18:1/20:0)", "1-oleoyl-..."
_CHAIN_RE = re.compile(
    r"\d+:\d|(?:laur|myrist|palmit|stear|ole|linol|linole|linolen|arachid|arachidon|behen|lignocer|nervon"
    r"|(?:do|tetra|penta|hexa|hepta|octa|nona)dec|[ei]*icos|(?:hen|do|tri|tetra|penta|hexa)cos)[a-z]*yl(?![a-z]*ate\b)", re.I)
# "sphingomyelin (d18:1/14:0, d16:1/16:0)*": the measurement cannot tell these isomers apart
_ISOMERS_RE = re.compile(r"^(?P<head>[^()]+?)\s*\((?P<parts>[^()]*\d+:\d[^()]*,[^()]*\d+:\d[^()]*)\)\s*(?:\[\d+\])?\s*\*?$")
_BOTH_FORMS_NATURAL_RE = re.compile(r"(?:ose|itol|ulose)$")


def _spelling(name: str, fold_acids: bool = True) -> str:
    s = unicodedata.normalize("NFKC", name).translate(_GREEK).lower()
    s = _SALT_RE.sub(" ", _CHARGE_RE.sub(" ", s))
    for a, b in _SPELLING:
        s = s.replace(a, b)
    s = _TAUTOMER_RE.sub("", s)
    s = _SHORT_GREEK_RE.sub(lambda m: {"a": "alpha", "b": "beta"}[m.group(1)], s)
    return re.sub(r"ic acid\b", "ate", s) if fold_acids else s


def _glue(s: str) -> str:
    out = ""
    for tok in re.findall(r"[a-z]+|\d+", s):
        out += ("." if out and out[-1].isdigit() and tok[0].isdigit() else "") + tok  # "1,2" != "12"
    return out


def _as_written(name: str) -> str:
    s = unicodedata.normalize("NFKC", name).translate(_GREEK).lower()
    return " ".join(re.sub(r"ic acid\b", "ate", s).split())


def name_key(name: str) -> str:
    return _glue(_spelling(name))


def stereo_free_key(name: str) -> str:
    return _glue(_STEREO_RE.sub(" ", _spelling(name)))


def acid_key(name: str) -> str | None:
    """Stereo-free key of the "-ic acid" form ("L-homocysteate" -> "homocysteicacid"); None if not an acid name."""
    s, n = re.subn(r"ate\b", "ic acid", _spelling(name, fold_acids=False))
    return _glue(_STEREO_RE.sub(" ", s)) if n or re.search(r"ic acid\b", s) else None


def _has_acid_name(names: list[str], key: str) -> bool:
    return any(re.search(r"ic acid\b", n, re.I) and acid_key(n) == key for n in names)


def descriptors(name: str) -> set[str]:
    """Stereo descriptors with their locants: "(2R,3S)-..." -> {"2r", "3s"}, "D-..." -> {"d"}."""
    found: set[str] = set()
    for m in _STEREO_RE.finditer(_spelling(name)):
        tok = m.group(0).strip("- ")
        if tok in ("dl", "rac", "meso") or "±" in tok or "+/-" in tok:
            continue
        if m.group(0).startswith(("(+)", "(-)")):
            found.add(m.group(0)[1])
        else:
            found.update(t for t in re.split(r"[(),]+", tok) if t)
    return found


def _opposite(tok: str) -> str | None:
    m = re.match(r"^(\d*'?)(.+)$", tok)
    opp = _OPPOSITE.get(m.group(2)) if m else None
    return m.group(1) + opp if opp else None


def _is_abbreviation(note: str, main: str) -> bool:
    """"Cholesterol (Chol)", "Taurochenodeoxycholic acid (TCDCA)": letters of the note, in order, in the name."""
    if not re.fullmatch(r"[A-Za-z]{2,10}", note) or note[0].lower() != re.sub(r"[^a-z]", "", main.lower())[:1]:
        return False
    if note.islower() and len(note) > 4:  # a word ("oxidized", "fragment"), not an abbreviation
        return False
    it = iter(main.lower())
    return all(c in it for c in note.lower())


@lru_cache(maxsize=1)  # the two candidate lists of Reconciler read the same file
def _read_chebi(path: Path | None, ignore: frozenset[str]) -> tuple[dict, dict, dict, dict]:
    """(name key -> compounds, compound -> names, compound -> systematic names, acid key -> compounds)"""
    keys: dict[str, set[str]] = defaultdict(set)
    names: dict[str, list[str]] = defaultdict(list)
    systematic: dict[str, list[str]] = defaultdict(list)
    acids: dict[str, set[str]] = defaultdict(set)
    if path is not None and path.exists():
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
            next(f, None)
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 8 or (p[6] and p[6].lower() != "en"):
                    continue
                n = p[7] or p[2]
                if len(n) > MAX_NAME:
                    continue
                k = name_key(n)
                if k and k not in ignore:
                    keys[k].add(p[1])
                    names[p[1]].append(n)
                    if p[3] == "IUPAC NAME":
                        systematic[p[1]].append(n)
                    if "ic acid" in n.lower():
                        acids[acid_key(n) or ""].add(p[1])
    return keys, names, systematic, acids


class NameEvidence:
    def __init__(
        self,
        metabolites: list[ReconMetabolite],
        synonyms: dict[str, list[str]] | None = None,
        chebi_path: str | Path | None = CHEBI_NAMES,
        ignore_names: set[str] | None = None,
    ) -> None:
        """synonyms: linked ChEBI names per base id; chebi_path=None disables the full ChEBI dictionary.
        ignore_names: names left out of both ChEBI dictionaries (evaluation of unlisted names)."""
        self._ignore = {name_key(n) for n in ignore_names or ()}
        synonyms = synonyms or {}
        self.ids = {m.base_id for m in metabolites}
        self._names = {m.base_id: m.clean_name for m in metabolites}
        self._heavy = {m.base_id: heavy_formula(m.formula) for m in metabolites}
        # Generic lipid pools (R groups): "PC (18:1)" names one species, not the pool.
        self._pool = {m.base_id for m in metabolites if re.search(r"R(?![a-z])", m.formula or "")}
        self._own: dict[str, set[str]] = defaultdict(set)  # key of a Recon3D name -> base ids
        self._any: dict[str, set[str]] = defaultdict(set)  # ... or of a linked synonym
        self._free: dict[str, set[str]] = defaultdict(set)  # same without stereo descriptors
        self._free_of: dict[str, set[str]] = defaultdict(set)
        self._own_names: dict[str, set[str]] = {}
        self._desc_own: dict[str, set[str]] = {}
        self._desc_any: dict[str, set[str]] = {}
        self._chebi_of = {m.base_id: {c.replace("CHEBI:", "").strip() for c in m.annotations.get("chebi", [])}
                          - set(WRONG_CHEBI.get(m.base_id, ())) for m in metabolites}
        self._wrong = {b: {name_key(n) for n in ns if n != "*"} for b, ns in WRONG_NAMES.items()}
        for m in metabolites:
            own = {m.name, m.clean_name}
            for pat in _RECON_NOISE_RES:
                own |= {pat.sub("", n) for n in own}
            own |= set(builtin_synonyms(m.clean_name))
            linked = [n for n in synonyms.get(m.base_id, []) if name_key(n) not in self._ignore]
            self._own_names[m.base_id] = own
            for n in own:
                self._own[name_key(n)].add(m.base_id)
            for n in [*own, *linked]:
                self._any[name_key(n)].add(m.base_id)
                fk = stereo_free_key(n)
                self._free[fk].add(m.base_id)
                self._free_of[m.base_id].add(fk)
            self._desc_own[m.base_id] = set().union(*(descriptors(n) for n in own))
            self._desc_any[m.base_id] = self._desc_own[m.base_id].union(*(descriptors(n) for n in linked))
        for table in (self._own, self._any, self._free):
            table.pop("", None)
        self._chebi_path = Path(chebi_path) if chebi_path else None
        self._chebi: dict[str, set[str]] | None = None
        self._chebi_names: dict[str, list[str]] = {}
        self._chebi_systematic: dict[str, list[str]] = {}
        self._chebi_acids: dict[str, set[str]] = {}
        self._linked = {
            m.base_id: [n for n in synonyms.get(m.base_id, []) if name_key(n) not in self._ignore] for m in metabolites
        }

    # ------------------------------------------------------------------ full ChEBI dictionary
    def _chebi_ids(self, key: str) -> set[str]:
        if self._chebi is None:
            self._chebi, self._chebi_names, self._chebi_systematic, self._chebi_acids = _read_chebi(self._chebi_path, frozenset(self._ignore))
        return self._chebi.get(key, set())

    def _acid_clash(self, query: str, base_id: str) -> bool:
        """True if "-ic acid" = "-ate" would merge two compounds. ChEBI calls the homocysteine anion
        "L-homocysteate", but homocysteic acid is the sulfonic acid. The acid must be a ChEBI name of
        compounds whose systematic names all differ from this metabolite's, and not a name of its own."""
        key = acid_key(query)
        if not key or base_id in self._own.get(name_key(query), ()) or _has_acid_name(self._linked[base_id], key):
            return False
        self._chebi_ids("")  # loads the dictionary
        mine = {stereo_free_key(n) for c in self._chebi_of[base_id] for n in self._chebi_systematic.get(c, ())}
        others = [{stereo_free_key(n) for n in self._chebi_systematic.get(c, ())}
                  for c in self._chebi_acids.get(key, set()) - self._chebi_of[base_id]]
        others = [o for o in others if o]
        return bool(mine and others) and not any(o & mine for o in others)

    # ------------------------------------------------------------------ one name
    def _narrow(self, key: str) -> set[str]:
        """Metabolites with this name. A metabolite's own Recon3D name outranks a linked synonym
        (Recon3D links creatine to the ChEBI entry of creatinine), unless both have the same formula:
        those are duplicate entries (caproic / hxa) and only a curator can tell which one is meant."""
        own, linked = self._own.get(key, set()), self._any.get(key, set())
        if not own:
            return linked
        formulas = {self._heavy[b] for b in own}
        return own | {b for b in linked if self._heavy[b] in formulas}

    def _disagrees(self, query: str, base_id: str) -> bool:
        have_own, have_any = self._desc_own[base_id], self._desc_any[base_id]
        for tok in descriptors(query):
            opp = _opposite(tok)
            if opp and opp in (have_own or have_any) and tok not in have_own:
                return True
        return False

    @staticmethod
    def _geometry_token(tok: str) -> bool:
        return re.sub(r"[\d']", "", tok) in ("cis", "trans", "e", "z")

    def _geometry(self, query: str) -> bool:
        return any(self._geometry_token(t) for t in descriptors(query))

    def _check_plain(self, query: str, base_id: str) -> str:
        if name_key(query) in self._wrong.get(base_id, ()):
            return CONFLICT
        verdict = self._match_name(query, base_id)
        return CONFLICT if verdict in SUPPORTED and self._acid_clash(query, base_id) else verdict

    def _match_name(self, query: str, base_id: str) -> str:
        if query in self.ids:  # a BiGG id typed as such (case-sensitive: "DCA" is not dca)
            return EXACT if query == base_id else CONFLICT
        key = name_key(query)
        if not key:
            return NO_EVIDENCE
        hits = self._narrow(key)
        if base_id in hits:
            if len(hits) == 1:
                return EXACT
            return self._stereo_default(query, base_id, hits)
        if hits:
            return CONFLICT if base_id not in self._any.get(key, ()) else AMBIGUOUS
        free = stereo_free_key(query)
        compounds = self._chebi_ids(key)
        related = base_id in self._free.get(free, ())
        if compounds:
            if compounds & self._chebi_of[base_id]:
                return EXACT
            mine = self._free_of[base_id]
            related = related or any(stereo_free_key(n) in mine for c in compounds for n in self._chebi_names[c])
            if not related:
                return CONFLICT
        if not related:
            return NO_EVIDENCE
        if self._disagrees(query, base_id):
            return CONFLICT
        if self._geometry(query) and not any(self._geometry_token(t) for t in self._desc_any[base_id]):
            return AMBIGUOUS  # "cis-vaccenic acid" -> "Vaccenic acid": Recon3D does not say which one
        return self._stereo_default(query, base_id, self._free.get(free, set()) | {base_id})

    def _stereo_default(self, query: str, base_id: str, hits: set[str]) -> str:
        """Several metabolites share the name: accept only an enantiomer pair with a clear default form."""
        stem = re.sub(r"__[LDRS]$", "", base_id)
        if len(hits) == 1:
            return STEREO
        others = {h for h in hits if not self._disagrees(query, h)} - {base_id}
        if not others:
            return STEREO
        if any(re.sub(r"__[LDRS]$", "", h) != stem for h in others):
            return AMBIGUOUS
        # Both forms of pentoses / polyols occur in human metabolism (D-/L-xylulose, D-/L-arabitol).
        if _BOTH_FORMS_NATURAL_RE.search(stereo_free_key(query)):
            return AMBIGUOUS
        return STEREO if base_id.endswith("__L") else AMBIGUOUS

    @staticmethod
    def _reorder(q: str) -> str:
        """"Glutathione, reduced (GSH)" -> "reduced glutathione (GSH)"."""
        m = _GLUTATHIONE_RE.match(q)
        return f"{m.group('state')} glutathione{m.group('rest')}" if m else q

    def sharers(self, query: str, base_id: str) -> list[str]:
        """Other Recon3D metabolites the name fits as well (for the review reason)."""
        q = self._reorder(clean_query(query))
        hits = self._any.get(name_key(q), set()) | self._free.get(stereo_free_key(q), set())
        return sorted(hits - {base_id})

    def check(self, query: str, base_id: str) -> str:
        q = self._reorder(clean_query(query))
        verdict = self._check_plain(q, base_id)
        if verdict != NO_EVIDENCE:
            return verdict
        # "Adenosine diphosphate (ADP)": the name and the note must both point to this metabolite.
        m = _PAREN_RE.match(q)
        if not m:
            return verdict
        main, note = m.group("main"), m.group("note").strip()
        v_main = self._check_plain(main, base_id)
        if v_main not in SUPPORTED:
            return v_main
        if _CHAIN_LENGTH_RE.match(note):
            return NO_EVIDENCE if base_id in self._pool else v_main
        if _HARMLESS_NOTE_RE.match(note) or _is_abbreviation(note, main):
            return v_main
        v_note = self._check_plain(note, base_id)
        return v_main if v_note in SUPPORTED else (CONFLICT if v_note == CONFLICT else NO_EVIDENCE)

    def code_reads_as(self, code: str) -> str | None:
        """What else a Recon3D code may mean when it is read as a name: ids of other metabolites ("nac"), or
        "ChEBI" if it is a name of a compound that is not linked to this metabolite ("dopa" for dopamine)."""
        key = name_key(code)
        own = self._own.get(key, set())
        hits = own if code in own else self._any.get(key, set())  # "iodine" is also the Recon3D name of iodine
        if hits - {code}:
            return ",".join(sorted(hits - {code}))
        return "ChEBI" if not hits and self._chebi_ids(key) - self._chebi_of[code] else None

    def lookup(self, query: str) -> str | None:
        """The one metabolite this exact name belongs to, if the dictionaries leave no doubt."""
        q = self._reorder(clean_query(query))
        key = name_key(q)
        if len(key) < MIN_LOOKUP_KEY:
            return None
        hits = self._narrow(key)
        if len(hits) != 1:
            return None
        base_id = next(iter(hits))
        return None if self._acid_clash(q, base_id) else base_id

    def only_class(self, query: str, base_id: str) -> bool:
        """True if the name states the fatty acids and the metabolite is the record of the whole lipid class, as
        "ceramide (d18:1/20:0)" and "Ceramide". A dictionary that lists this very name for the record outranks this."""
        return (base_id in self._pool and bool(_CHAIN_RE.search(query)) and not _CHAIN_RE.search(self._names[base_id])
                and self.check(query, base_id) not in SUPPORTED)

    def listed_isomer(self, query: str) -> str | None:
        """The one metabolite that is named among the isomers in "sphingomyelin (d18:1/14:0, d16:1/16:0)*"."""
        m = _ISOMERS_RE.match(clean_query(query))
        if not m:
            return None
        parts = [re.sub(r"\s*\[\d+\]", "", p).strip() for p in m["parts"].split(",")]
        hits = {b for p in parts if (b := self.lookup(f"{m['head']} ({p})"))} - self._pool
        return next(iter(hits)) if len(hits) == 1 else None

    def bridge(self, query: str) -> tuple[str, str] | None:
        """(base id, exact | stereo): the one metabolite reached through another ChEBI name of the compound.

        Recon3D links only some metabolites to ChEBI, so "Epinephrine" is not a known name of adrnl
        ("Adrenaline"); ChEBI lists both names for one compound. "exact": the other name is a
        Recon3D name as it stands, and ChEBI uses both names for the same compounds. "stereo": anything weaker, i.e. the names agree only without
        stereo descriptors (maleate / fumarate) or one name is wider. That can
        join different compounds, so it is a suggestion and no confirmation."""
        q = self._reorder(clean_query(query))
        key = name_key(q)
        if len(key) < MIN_LOOKUP_KEY or q in self.ids or self._any.get(key):
            return None
        names = [n for c in self._chebi_ids(key) for n in self._chebi_names[c] if len(name_key(n)) >= MIN_LOOKUP_KEY]
        for level, table, key_of in ((EXACT, self._own, name_key), (STEREO, self._free, stereo_free_key)):
            hits = {b for n in names for b in table.get(key_of(n), ())}
            if hits:
                base_id = next(iter(hits))
                if len(hits) > 1 or base_id in self._pool or self.check(query, base_id) not in SUPPORTED:
                    return None
                if level == EXACT and not self._same_compounds(q, base_id):
                    level = STEREO
                return base_id, level
        return None

    def _called(self, name: str) -> set[str]:
        """ChEBI compounds with this very name: stereo prefixes, salts and word breaks count
        ("propyl acetate" is an ester, "propylacetic acid" is not); only case and -ic acid / -ate do not."""
        written = _as_written(name)
        return {c for c in self._chebi_ids(name_key(name)) if any(_as_written(n) == written for n in self._chebi_names[c])}

    def _same_compounds(self, query: str, base_id: str) -> bool:
        """Does ChEBI use the query and one of the metabolite's Recon3D names for the same compounds?"""
        asked = self._called(query)
        return bool(asked) and any(asked == self._called(n) for n in self._own_names[base_id])

    def spelling_candidates(self, query: str) -> dict[str, str]:
        """Metabolites whose name is one letter away from a name no dictionary knows: {base id: name}.

        One letter also separates real compounds (folic / oleic), so this is only a suggestion. In lipid
        shorthand a letter is the class ("C24:0", "CE 24:0"), never a typo."""
        q = self._reorder(clean_query(query))
        if _LIPID_SHORTHAND_RE.match(q):
            return {}
        key = name_key(q)
        if len(key) < MIN_LOOKUP_KEY or q in self.ids or self._any.get(key) or self._chebi_ids(key):
            return {}
        letters = "abcdefghijklmnopqrstuvwxyz"
        near: set[str] = set()
        for i in range(len(key) + 1):
            head, tail = key[:i], key[i:]
            near.update(head + c + tail for c in letters)
            if tail and tail[0].isalpha():
                near.add(head + tail[1:])
                near.update(head + c + tail[1:] for c in letters)
                if len(tail) > 1 and tail[1].isalpha():
                    near.add(head + tail[1] + tail[0] + tail[2:])
        found = {b: k for k in sorted(near) if len(k) >= MIN_LOOKUP_KEY for b in self._any.get(k, ())}
        return {b: next((n for n in self._linked[b] if name_key(n) == k), self._names[b]) for b, k in found.items()}


def split_recon_entries(
    synonyms: dict[str, list[str]], metabolites: list[ReconMetabolite]
) -> tuple[dict[str, str], dict[str, str], dict[str, list[str]]]:
    """(codes, Recon3D names, other names) of a dictionary whose entries start with code and Recon3D name (v4).

    codes: {"glc__D" or, as in Recon3D.json, "glc__D_c": base id}, to be compared exactly as written. Recon3D names:
    {name: base id}, without the names that Recon3D gives to several metabolites. Both are empty for v1-v3."""
    codes: dict[str, str] = {}
    owners: dict[str, set[str]] = defaultdict(set)
    other = dict(synonyms)
    for m in metabolites:
        names = synonyms.get(m.base_id, [])
        if names[:2] != [m.base_id, m.name]:
            continue
        other[m.base_id] = names[2:]
        owners[" ".join(m.name.split())].add(m.base_id)
        for c in m.compartments:
            codes.setdefault(f"{m.base_id}_{c}", m.base_id)
    codes.update({b: b for bs in owners.values() for b in bs})  # a code itself outranks code + compartment
    return codes, {n: next(iter(bs)) for n, bs in owners.items() if len(bs) == 1}, other


def load_synonyms(*paths: str | Path | None) -> dict[str, list[str]]:
    """{base id: names}; the names of several files are put together."""
    out: dict[str, list[str]] = {}
    for path in paths:
        if path and Path(path).exists():
            for b, names in json.loads(Path(path).read_text(encoding="utf-8")).items():
                out[b] = [*out.get(b, []), *names]
    return out
