"""Rule-based step for lipids, run before the model (reconcile.Reconciler).

A lipid name states a class and its fatty acids: "PC(16:0/18:1)", "1-palmitoyl-2-oleoyl-GPC". The step reads
both (parse) and answers in this order (LipidRules.find):
  exact   Recon3D has this very lipid:            PC(16:0/0:0)  -> pcholpalm_hs
  class   it only has the record of the class:    PC(16:0/18:1) -> pchol_hs   (CLASS_ONLY, not an exact match)
  none    it has neither:                         PC(P-16:0/18:1)
Names it cannot read completely (other compounds, oxidized chains, one chain where the class has two) get None
and go to the model as before.

The exact records are not listed by hand: the same parser reads the Recon3D names and their synonyms. Only the
class records are (CLASS_ENTRIES).
"""

from __future__ import annotations

import re
import unicodedata
from collections import defaultdict
from dataclasses import dataclass, field, replace

from plain_to_recon.recon_loader import ReconMetabolite

# ---------------------------------------------------------------- rule table: class -> its record in Recon3D
# Several records: the first one that the Recon3D version in use has. (): Recon3D has no record of this class.
CLASS_ENTRIES: dict[str, tuple[str, ...]] = {
    "PC": ("pchol_hs",), "PC-O": ("ak2gchol_hs",), "PC-P": (), "PAF": ("paf_hs",),
    "PE": ("pe_hs",), "PE-O": ("ak2gpe_hs",), "PE-P": ("dak2gpe_hs",),
    "PS": ("ps_hs",), "PI": ("pail_hs",), "PG": ("pglyc_hs",), "CL": ("clpn_hs",),
    "PA": ("pa_hs",), "PA-O": ("ak2gp_hs",), "PA-P": ("M00627",), "PE-NMe": ("C01241",), "PE-NMe2": ("M02758",),
    "PS-O": (), "PS-P": (), "PI-O": (), "PI-P": (), "PG-O": (), "PG-P": (), "BMP": (),
    "LPC": ("lpchol_hs",), "LPC2": ("M00535", "lpchol_hs"), "LPC-O": ("ak2lgchol_hs",), "LPC-P": (),
    "LPE": ("M00511",), "LPE2": (), "LPE-O": (), "LPE-P": ("M00223",),
    "LPG": ("1glyc_hs",), "LPG2": (), "LPA": ("alpa_hs",), "LPA2": (), "LPA-O": ("C03968",), "LPA-P": ("M00222",),
    "LPS": (), "LPS2": (), "LPI": (), "LPI2": (),
    "MG": ("mag_hs",), "MG2": ("mag_hs",), "DG": ("dag_hs",), "DG-O": ("ak2g_hs",), "DG-P": ("M00512",),
    "TG": ("tag_hs",),
    "SM": ("sphmyln_hs",), "CerPE": (),
    "Cer": ("crm_hs",), "DHCer": ("dhcrm_hs",), "PhytoCer": ("phcrm_hs",), "CerP": ("crmp_hs",),
    "HexCer": ("gluside_hs",), "GalCer": ("galside_hs",), "LacCer": ("galgluside_hs",), "SulfoHexCer": ("sgalside_hs",),
    "Gb3": ("thcrm_hs",), "Gb4": ("gbside_hs",), "GM1": ("gm1_hs",), "GM2": ("gm2_hs",), "GM3": ("gm3_hs",), "GD3": ("gd3_hs",),
    "CE": ("xolest_hs", "xolest2_hs"),
}
_LYSO = {"PC": "LPC", "PE": "LPE", "PS": "LPS", "PI": "LPI", "PG": "LPG", "PA": "LPA"}
_SPHINGO = {"SM", "Cer", "CerP", "CerPE", "HexCer", "GalCer", "LacCer", "SulfoHexCer", "Gb3", "Gb4", "GM1", "GM2", "GM3", "GD3"}
# Fatty acids of the class, and the fewest carbons of a name that gives only their sum: "TG(54:6)", "SM(d34:1)"
_N_CHAINS = {"PC": (2, 26), "PE": (2, 26), "PS": (2, 26), "PI": (2, 26), "PG": (2, 26), "PA": (2, 26), "BMP": (2, 26),
             "PE-NMe": (2, 26), "PE-NMe2": (2, 26),
             "DG": (2, 24), "TG": (3, 30), "CL": (4, 56), "MG": (1, 0), "CE": (1, 0), **{c: (1, 0) for c in _LYSO.values()},
             **{c: (2, 28) for c in _SPHINGO}}

# ---------------------------------------------------------------- how the classes are written
_HEADS: dict[str, str] = {
    "PC": r"pc|gpcho|phosphatidylcholines?", "PE": r"pe|gpetn|phosphatidylethanolamines?",
    "PS": r"ps|gpser|phosphatidylserines?", "PI": r"pi|gpins|phosphatidylinositols?",
    "PG": r"pg|gpgro|phosphatidylglycerols?", "PA": r"pa|gpa|phosphatidic acids?|phosphatidates?",
    "PE-NMe2": r"pe-nme2", "PE-NMe": r"pe-nme", "CL": r"cl|cardiolipins?", "BMP": r"bmp|lbpa",
    "LPC": r"lpc|lyso[- ]?pc|lyso[- ]?phosphatidylcholines?", "LPE": r"lpe|lyso[- ]?pe|lyso[- ]?phosphatidylethanolamines?",
    "LPS": r"lps|lyso[- ]?ps|lyso[- ]?phosphatidylserines?", "LPI": r"lpi|lyso[- ]?pi|lyso[- ]?phosphatidylinositols?",
    "LPG": r"lpg|lyso[- ]?pg|lyso[- ]?phosphatidylglycerols?",
    "LPA": r"lpa|lyso[- ]?pa|lyso[- ]?phosphatidic acids?|lyso[- ]?phosphatidates?",
    "MG": r"mg|mag|monoacylglycerols?|monoglycerides?", "DG": r"dg|dag|diacylglycerols?|diglycerides?",
    "TG": r"tg|tag|triacylglycerols?|triglycerides?", "SM": r"sm|(?:dihydro)?sphingomyelins?", "CerPE": r"cerpe|pe-cer",
    "Cer": r"cer|(?:dihydro)?ceramides?", "CerP": r"cerp|c1p|ceramide[- ]1-phosphate",
    "HexCer": r"hexcer|glccer|glucosylceramides?|glycosyl ?ceramides?|hexosylceramides?|glucocerebrosides?",
    "GalCer": r"galcer|galactosylceramides?|galactocerebrosides?", "LacCer": r"laccer|lactosylceramides?|hex2cer",
    "SulfoHexCer": r"shexcer|sulfatides?|sulfohexcer", "CE": r"ce|cholesteryl esters?|cholesterol esters?",
    "Gb3": r"gb3|gb3cer", "Gb4": r"gb4|gb4cer", **{g: rf"(?:ganglioside )?{g}" for g in ("GM1", "GM2", "GM3", "GD3")},
}
_HEAD_RE = re.compile("^(?:" + "|".join(f"(?P<{c.replace('-', '_')}>{p})" for c, p in _HEADS.items())
                      + r")(?: ?(?P<biocrates>aa|ae|a)(?= ?c\d))?[\s:-]*(?=[(\d]|[cdtmop]-?\d|[op]-)", re.I)
# One fatty acid (or the sum): link O-/P-/d/t/m, branched i-/a-, carbons:double bonds, "e"/"p" after the numbers, positions, "(2OH)", ";O2"
_CHAIN = re.compile(
    r"(?P<link>[op]-|[dtm])?(?P<branch>[ai]-)?c?(?P<c>\d{1,2}):(?P<d>\d{1,2})(?P<after>[ep](?![a-z]))?"
    r"(?:\((?P<pos>\d+[ez]?(?:,\d+[ez]?)*)\)|[ -]?\(?(?:n|w|ω)-?(?P<omega>\d{1,2})(?P<either> ?or ?n?-?\d{1,2})?\)?)?"
    r"(?P<oh>\(2?-?oh\)|;oh)?(?:;o2|;2o)?$", re.I)
# Marks of the table, not of the compound: "_A", "*", "[1]", "[iso2]", "(rep)"
_TAIL_RE = re.compile(r"(?:\s*\*+|\s*\[(?:\d+|iso\d*|rac)\]|\s*\(rep\)|(?<=\))_[A-Z])+$", re.I)
_BACKBONE = {"sphingosine": "d18:1", "sphinganine": "d18:0", "sphingadienine": "d18:2", "sphingadiene": "d18:2",
             "heptadecasphingosine": "d17:1", "hexadecasphingosine": "d16:1"}

# ---------------------------------------------------------------- fatty acids written as words
_ACYLS: dict[str, str] = {
    "capro": "6:0", "hexano": "6:0", "caprylo": "8:0", "octano": "8:0", "capro(?=yl.*10:0)": "10:0", "decano": "10:0",
    "lauro|laur|dodecano": "12:0", "tridecano": "13:0", "myristo|tetradecano": "14:0", "myristoleo|tetradeceno": "14:1",
    "pentadecano": "15:0", "palmito|hexadecano": "16:0", "palmitoleo|hexadeceno": "16:1", "margaro|heptadecano": "17:0",
    "heptadeceno": "17:1", "stearo|octadecano": "18:0", "oleo|octadeceno": "18:1", "linoleo|octadecadieno": "18:2",
    "linoleno?|alpha-linoleno|gamma-linoleno|octadecatrieno": "18:3", "nonadecano": "19:0", "nonadeceno": "19:1",
    "arachido|e?icosano": "20:0", "e?icoseno|gondoo": "20:1", "e?icosadieno|dihomo-linoleo": "20:2",
    "e?icosatrieno|dihomo-linoleno?|dihomo-gamma-linoleno": "20:3", "arachidono?|e?icosatetraeno": "20:4",
    "e?icosapentaeno": "20:5", "heneicosano": "21:0", "beheno|docosano": "22:0", "eruco|docoseno": "22:1",
    "docosadieno": "22:2", "docosatrieno": "22:3", "adreno|docosatetraeno": "22:4", "docosapentaeno": "22:5",
    "docosahexaeno": "22:6", "tricosano": "23:0", "lignocero|tetracosano": "24:0", "nervono|tetracoseno": "24:1",
    "cerotoy?|hexacosano": "26:0", "vacceno": "18:1(11)",
}
_ACYL_LIST = [(re.compile(rf"(?:{p})yl$"), code) for p, code in _ACYLS.items()]
_A = r"(?:\(2-hydroxy[a-z]+yl\)|\((?:\d+[ez]?,?)+-[a-z]+yl\)|(?:alpha-|gamma-|dihomo-(?:gamma-)?)?[a-z]+yl)"  # a word that _acyl must know
_GP = (r"(?:-?gp(?P<g1>[ceisga])|-?(?:sn-)?-?glycero-?(?:3-)?-?phospho(?:-1-)?-?(?:ryl)?"
       r"(?P<g2>choline|ethanolamine|inositol|serine|glycerol)|-?(?:sn-)?-?glycero(?:l )?-?(?P<g4>3-phosphate))")
_GP_CLASS = {"c": "PC", "e": "PE", "i": "PI", "s": "PS", "g": "PG", "a": "PA",
             "choline": "PC", "ethanolamine": "PE", "inositol": "PI", "serine": "PS", "glycerol": "PG", "3-phosphate": "PA"}
_WORDS: list[tuple[str, re.Pattern[str]]] = [
    ("plasmalogen", re.compile(rf"^1-\(1-enyl-(?P<a>{_A})\)-(?:2-(?P<b>{_A}))?{_GP}$")),
    ("plasmenyl", re.compile(rf"^1-(?P<a>{_A})plasmenyl(?P<g2>choline|ethanolamine)$")),
    ("gp2", re.compile(rf"^1-(?P<a>{_A})-2-(?P<b>{_A}){_GP}$")),
    ("gp-di", re.compile(rf"^(?:1,2-)?di-?(?P<a>{_A})(?:{_GP}|-?phosphatidyl-?(?P<g3>choline|ethanolamine|inositol|serine|glycerol))$")),
    ("gp1", re.compile(rf"^(?P<sn>[12])-(?P<a>{_A}){_GP}$")),
    ("ceramide", re.compile(rf"^(?P<sugar>gly?cosyl-|glucosyl-|galactosyl-|lactosyl-)?n-(?P<a>{_A})-(?:d-erythro-)?(?P<base>" + "|".join(_BACKBONE) + ")$")),
    ("sulfatide", re.compile(rf"^3-sulfo-(?P<a>{_A})-galactosylceramide$")),
    ("sphingomyelin", re.compile(rf"^(?P<a>{_A}) (?P<base>dihydro)?sphingomyelin$")),
    ("glycerol-di", re.compile(r"^(?:1,[23]-)?di-?(?P<a>[a-z]+?yl)(?:-sn-)?-?glycerol$")),
    ("glycerol2", re.compile(rf"^(?:1-)?(?P<a>{_A})-(?:[23]-)?(?P<b>{_A})(?:-sn-|-rac-)?-?glycerol$")),
    ("glycerol1", re.compile(rf"^(?P<sn>[12])-(?P<a>{_A})(?:-sn-|-rac-)?[- ]?glycerol$")),
]
# Double bonds meant by a fatty acid without positions: the usual one of human metabolism
_USUAL = {"14:1": (9,), "16:1": (9,), "18:1": (9,), "18:2": (9, 12), "18:3": (9, 12, 15), "20:1": (11,), "20:2": (11, 14),
          "20:3": (8, 11, 14), "20:4": (5, 8, 11, 14), "20:5": (5, 8, 11, 14, 17), "22:1": (13,), "22:4": (7, 10, 13, 16),
          "22:5": (7, 10, 13, 16, 19), "22:6": (4, 7, 10, 13, 16, 19), "24:1": (15,)}


@dataclass(frozen=True)
class Lipid:
    """cls: key of CLASS_ENTRIES. chains: fatty acids in the order of the name ("d18:1", "16:0"); one sum if total."""
    cls: str
    chains: tuple[str, ...]
    total: bool = False
    bonds: tuple[int, ...] = ()  # double-bond positions of the only unsaturated fatty acid, if the name gives them
    sn_given: bool = True  # False: "LPC(18:1)", the position on glycerol is not stated


@dataclass(frozen=True)
class LipidHit:
    kind: str  # "exact", "class" or "none"
    base_id: str | None
    listed: bool = False  # the name lists several isomers and only some of them have this exact record
    lipids: tuple[Lipid, ...] = field(default=(), compare=False)


# ---------------------------------------------------------------- parser
def _acyl(word: str) -> str | None:
    if m := re.fullmatch(r"\(([\dez,]+)-((?!hydroxy)[a-z]+yl)\)", word):  # "(9Z-octadecenoyl)"
        return f"{code}({m[1]})" if (code := _acyl(m[2])) else None
    plain = re.sub(r"^\(?(?:2-)?hydroxy|\)$", "", word)
    if plain != word:
        return f"{code}(oh)" if (code := _acyl(plain)) else None
    return next((code for rx, code in _ACYL_LIST if rx.fullmatch(word)), None)


def _bonds(pos: str | None, omega: str | None, c: int, d: int) -> tuple[int, ...]:
    if pos:
        return tuple(-int(p[:-1]) if p[-1] in "eE" else int(p.strip("zZ")) for p in pos.split(","))  # "9E" is not "9Z"
    if omega and d and not pos:
        last = c - int(omega)
        return tuple(last - 3 * k for k in range(d - 1, -1, -1))
    return ()


def _shorthand(cls: str, text: str, biocrates: str = "", dihydro: bool = False) -> Lipid | None:
    """The lipid of one chain text: "16:0/18:1(9Z)", "O-16:0_18:1", "d18:1/16:0", "54:6"."""
    text = re.sub(r"\s*\[\d+\]$", "", text.strip().lower()).replace(" ", "")
    parts = re.split(r"[/_]", text)
    found = [m for p in parts if (m := _CHAIN.fullmatch(p))]
    if len(found) != len(parts):
        return None
    links = {(m["link"] or "").strip("-") or {"e": "o", "p": "p"}.get((m["after"] or "").lower(), "") for m in found} - {""}
    links |= {"o"} if biocrates == "ae" else set()
    free = [i for i, m in enumerate(found) if m["c"] == "0"]
    real = [m for m in found if m["c"] != "0"]
    if not real or len(links) > 1 or any(int(m["d"]) * 2 >= int(m["c"]) for m in real):
        return None
    link = next(iter(links), "")
    n, least = _N_CHAINS[cls]
    codes = tuple(f"{int(m['c'])}:{int(m['d'])}" + ("(oh)" if m["oh"] else "") + (m["branch"] or "") for m in real)
    unsaturated = [m for m in real[cls in _SPHINGO:] if m["d"] != "0"]
    bonds = _bonds(unsaturated[0]["pos"], None if unsaturated[0]["either"] else unsaturated[0]["omega"], int(unsaturated[0]["c"]), int(unsaturated[0]["d"])) if len(unsaturated) == 1 else ()

    if cls in _SPHINGO:
        if link in ("o", "p", "m") or free or len(real) > 2 or any(m["link"] for m in real[1:]):
            return None
        base = link or ("d" if len(real) == 1 or codes[0] in ("18:1", "18:0", "18:2") else "")
        if not base or (len(real) == 1 and int(real[0]["c"]) < least):
            return None
        if cls == "Cer":
            cls = "PhytoCer" if base == "t" else "DHCer" if (len(real) == 2 and codes[0].endswith(":0")) or dihydro else "Cer"
        elif base == "t":
            return None
        return Lipid(cls, (base + codes[0], *codes[1:]), len(real) == 1, bonds)
    if link in ("d", "t", "m") or any(m["oh"] for m in real):
        return None
    suffix, sn_given = "", True
    if cls in _LYSO and len(real) == 1 and len(free) == 1:  # "PC(16:0/0:0)", "PE(0:0/18:2)"
        cls, suffix, sn_given = _LYSO[cls], "2" if free == [0] and "_" not in text else "", "_" not in text
    elif cls in _LYSO.values():
        suffix, sn_given = "2" if free == [0] and "_" not in text else "", bool(free) and "_" not in text
    elif cls in ("DG", "TG", "MG") and free and len(found) == 3:
        cls = {1: "MG", 2: "DG"}[len(real)]
        suffix = "2" if cls == "MG" and free == [0, 2] else ""
    elif cls == "MG":
        sn_given = False
    elif free:
        return None
    n, least = _N_CHAINS[cls]
    total = len(real) == 1 and n > 1
    if (total and int(real[0]["c"]) < least) or (not total and len(real) != n):
        return None
    if link:
        if f"{cls}-{link.upper()}" not in CLASS_ENTRIES or suffix:
            return None
        cls = "PAF" if cls == "PC" and link == "o" and codes[1:] == ("2:0",) else f"{cls}-{link.upper()}"
    return Lipid(cls + suffix, codes, total, bonds, sn_given)


def _from_words(name: str, codes: str | None) -> list[Lipid]:
    """Lipids written out: "1-palmitoyl-2-oleoyl-GPC (16:0/18:1)", "N-stearoyl-sphingosine". codes: text in the brackets."""
    for kind, rx in _WORDS:
        m = rx.match(name)
        if not m:
            continue
        g = m.groupdict()
        acyls = [_acyl(g[k]) for k in ("a", "b") if g.get(k)]
        if None in acyls:
            continue
        head = _GP_CLASS.get(g.get("g1") or g.get("g2") or g.get("g3") or g.get("g4") or "", "")
        if kind in ("gp-di", "glycerol-di"):
            acyls *= 2
        if kind in ("plasmalogen", "plasmenyl"):
            cls, text = head, "P-" + "/".join([*acyls, "0:0"][:2])
        elif kind in ("gp2", "gp-di"):
            cls, text = head, "/".join(acyls)
        elif kind == "gp1":
            cls, text = head, f"{acyls[0]}/0:0" if g["sn"] == "1" else f"0:0/{acyls[0]}"
        elif kind == "glycerol1":
            cls, text = "MG", f"{acyls[0]}/0:0/0:0" if g["sn"] == "1" else f"0:0/{acyls[0]}/0:0"
        elif kind in ("glycerol2", "glycerol-di"):
            cls, text = "DG", "/".join(acyls)
        elif kind == "ceramide":
            sugar = (g["sugar"] or "").strip("-")
            cls = {"": "Cer", "lactosyl": "LacCer", "galactosyl": "GalCer"}.get(sugar, "HexCer")
            text = f"{_BACKBONE[g['base']]}/{acyls[0]}"
        elif kind == "sulfatide":
            cls, text = "SulfoHexCer", f"d18:1/{acyls[0]}"
        else:
            cls, text = "SM", f"{'d18:0' if g['base'] else 'd18:1'}/{acyls[0]}"
        lipid = _shorthand(cls, text)
        if not lipid:
            return []
        if codes:  # the brackets say it more exactly ("d18:2/16:0", "20:4n6") but must not contradict the words
            stated = [x for t in codes.split(",") if (x := _one_chain(lipid, t) if len(lipid.chains) == 1 else _shorthand(cls, t))]
            if not stated:
                return [lipid] if not re.search(r"\d+:\d", codes) else []
            return stated if kind in ("sphingomyelin", "ceramide", "sulfatide") or sorted(stated[0].chains) == sorted(lipid.chains) else []
        return [lipid]
    return []


def _one_chain(lipid: Lipid, code: str) -> Lipid | None:
    """"1-oleoyl-GPC (18:1)", "1-(1-enyl-stearoyl)-GPE (P-18:0)": the brackets hold only the fatty acid."""
    m = _CHAIN.fullmatch(code.strip().lower())
    if not m or len(lipid.chains) != 1 or f"{int(m['c'])}:{int(m['d'])}" != lipid.chains[0]:
        return None
    return Lipid(lipid.cls, lipid.chains, False, _bonds(m["pos"], None if m["either"] else m["omega"], int(m["c"]), int(m["d"])), True)


def parse(name: str) -> list[Lipid]:
    """The lipids a name can stand for: usually one, several for "sphingomyelin (d18:1/14:0, d16:1/16:0)".
    [] if this is no lipid with stated fatty acids, or if any part of the name is not understood."""
    s = unicodedata.normalize("NFKC", name or "").strip().translate(str.maketrans("αγ‐‑–", "ag---"))
    s = re.sub(r"^((?:di|tri|mono)acylglycerol) \([dtm]a?g\)", r"\1", s, flags=re.I)
    s = re.sub(r"(?<![a-z])a(?=-linolen)", "alpha", re.sub(r"(?<![a-z])g(?=-linolen)", "gamma", _TAIL_RE.sub("", s)))
    sn = re.match(r"sn-?([12])-(?=l)", s, re.I)  # "SN2-LPC (16:1)"
    s = s[sn.end():] if sn else s
    m = _HEAD_RE.match(s)
    if m:
        cls, head = next((c, h) for c in _HEADS if (h := m[c.replace("-", "_")]))
        rest = s[m.end():].strip()
        if rest.startswith("(") and rest.endswith(")"):
            rest = rest[1:-1]
        elif rest.count("(") != rest.count(")"):
            return []
        # commas separate isomers, but also double-bond positions: "18:2(9Z,12Z)"
        texts = re.split(r",(?![^()]*\))", rest)
        out = [_shorthand(cls, t, (m["biocrates"] or "").lower(), head.lower().startswith("dihydro")) for t in texts]
        if None in out:
            return []
        return [replace(x, cls=x.cls + "2" * (sn[1] == "2"), sn_given=True) for x in out] if sn else out
    low = s.lower()
    w = re.match(r"^(?P<name>.*?\S)\s*\((?P<codes>[^()]*(?:\([^()]*\)[^()]*)*)\)$", low)
    if w and (found := _from_words(w["name"], w["codes"])):
        return found
    return _from_words(low, None) if not w or not re.search(r"\d+:\d", w["codes"]) else []


# ---------------------------------------------------------------- lookup
class LipidRules:
    def __init__(self, metabolites: list[ReconMetabolite], synonyms: dict[str, list[str]] | None = None) -> None:
        ids = {m.base_id for m in metabolites}
        self.class_of = {c: next((e for e in entries if e in ids), None) for c, entries in CLASS_ENTRIES.items()}
        self.class_entries = {e for entries in CLASS_ENTRIES.values() for e in entries} & ids
        # (class, fatty acids) -> {base id: (rank, double bonds)}; rank 0: a Recon3D name says so, 1: a synonym does
        self._exact: dict[tuple[str, tuple[str, ...]], dict[str, tuple[int, tuple[int, ...]]]] = defaultdict(dict)
        for m in metabolites:
            if re.search(r"R(?![a-z])|X|FULLR", m.formula or "") or m.base_id in self.class_entries:
                continue  # a record of a whole class names no single lipid
            for rank, names in enumerate((self._pieces(m.name), (synonyms or {}).get(m.base_id, []))):
                read = [x[0] for n in names if len(x := parse(n)) == 1 and not x[0].total]
                for x in read:
                    self._exact[self._key(x)].setdefault(m.base_id, (rank, self._positions(m.name) or x.bonds))
                if read:
                    break  # the Recon3D name decides; a synonym that says something else is wrong

    @staticmethod
    def _pieces(name: str) -> list[str]:
        """"1-Eicosenoylglycerophosphocholine (Delta 11) ,Sn1-Lpc (20:1)" -> both names without the position."""
        s = re.sub(r",?\s*\(?Delta [\d, ]+\)?(?:-W\d)?", lambda m: ")" if m[0].endswith(")") and "(" not in m[0] else "", name, flags=re.I)
        return [re.sub(r"^sn1-|(?<=\d) pe(?=\))|(?<=pc) a(?= c\d)", "", p.strip(), flags=re.I) for p in [s, *re.split(r"\s*,\s*", s)]]

    @staticmethod
    def _positions(name: str) -> tuple[int, ...]:
        """Double bonds in "... (Delta 9,12)", "Cholest-5-En-3Beta-Yl (11Z-Eicosenoate)", "Cholesterol-Ester-7-Hexa"."""
        m = re.search(r"Delta ([\d, ]+)|\((\d+Z(?:,\d+Z)*)-|(?:Ester|3P)-([\d,]+)-", name, re.I)
        return tuple(int(x) for x in re.findall(r"\d+", m[1] or m[2] or m[3])) if m else ()

    @staticmethod
    def _key(x: Lipid) -> tuple[str, tuple[str, ...]]:
        return x.cls, x.chains if x.cls in _SPHINGO or x.cls.startswith("DHCer") else tuple(sorted(x.chains))

    def exact(self, x: Lipid) -> str | None:
        """The Recon3D record of this very lipid. Without double-bond positions the usual fatty acid is meant."""
        hits = {} if x.total else self._exact.get(self._key(x), {})
        unsaturated = [c for c in x.chains if c[0] not in "dt" and not c.endswith(":0")]
        usual = _USUAL.get(unsaturated[0], ()) if len(unsaturated) == 1 else ()
        want = x.bonds or usual
        fits = {b: r for b, (r, bonds) in hits.items() if not want or (bonds or usual) == want}
        return min(fits, key=lambda b: fits[b]) if fits else None  # the first of the best rank, in the order of Recon3D

    def find(self, name: str) -> LipidHit | None:
        lipids = tuple(parse(name))
        if not lipids:
            return None
        exact = [self.exact(x) for x in lipids]
        if any(exact):
            return LipidHit("exact", next(b for b in exact if b), len(lipids) > 1, lipids)
        entry = next((e for x in lipids if (e := self.class_of[x.cls])), None)
        return LipidHit("class", entry, False, lipids) if entry else LipidHit("none", None, False, lipids)
