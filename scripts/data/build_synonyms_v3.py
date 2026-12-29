"""Synonym dictionary v3: v2 plus names for Recon3D metabolites that v2 has no other name for.

  .venv/bin/python scripts/data/build_synonyms_v3.py    # -> data/recon3d_synonyms_v3.json, data/recon3d_names_claude.json, results/synonyms_v3_missing.csv

v2 names stay, except those that belong to another compound (plain_to_recon/wrong_links.py): Recon3D itself lists some
ChEBI numbers of other compounds, and their names came along ("Penicillin G" for a globoside). Found by comparing the
numbers with MetaNetX and the names with RefMet, then read one by one; charge forms and open isomers were left alone.
Only metabolites without an entry in v2 get new names. Sources:
  vmh_id   HMDB / ChEBI names (through MetaNetX) of the id that VMH, the database of the Recon3D authors, gives the
           metabolite. The pairs were read one by one; REJECTED holds the wrong or too general ones.
  peptide  "Asp-Lys-His" for "Aspartyl-Lysyl-Histidine": the residues in the name, in the BiGG id and in the formula agree
  lipid    systematic names and shorthand of acyl-CoAs, acylcarnitines, cholesterol esters, sphingomyelins and
           lysophospholipids; chain length, double bonds and OH/oxo groups must reproduce the Recon3D formula
Not in v3 but in recon3d_names_claude.json, which reconcile.py reads only with --claude-names:
  claude   names that Claude wrote from the Recon3D name (drug metabolites, bile acids, sterols, folates ...); no expert
           has checked them
A shorthand without double bond positions ("CAR 22:4") is given only if Recon3D has one such lipid of that formula.
A name that v2 or Recon3D gives to another metabolite is never added. Pools, proteins and glycan fragments
("Keratan sulfate I, degradation product 17") have no other name anywhere; they are listed in the CSV.
"""

from __future__ import annotations

import csv
import gzip
import json
import re
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from plain_to_recon.name_evidence import name_key, stereo_free_key
from plain_to_recon.nomenclature import builtin_synonyms
from plain_to_recon.recon_loader import load_recon3d
from plain_to_recon.review_policy import heavy_formula
from plain_to_recon.wrong_links import MOVED_NAMES, WRONG_CHEBI, WRONG_NAMES
from scripts.data.build_expert_testsets import id_table, plain_id
from scripts.data.build_synonyms_v2 import MNX, keys_of, open_isomer, usable

DATA, EXT = ROOT / "data", ROOT / "data" / "external"

# VMH ids whose names are not used
REJECTED = {
    "M02758": "HMDB entry is the free base, not the lipid", "xu1p__D": "HMDB entry mixes in D-ribulose 1-phosphate",
    "isochol": "HMDB entry is isochenodeoxycholic acid, the formula is a trihydroxy acid",
    "5dhf": "HMDB entry is the folate, not the dihydrofolate", "6thf": "HMDB entry is the folate, not the tetrahydrofolate",
    "Ndmelys": "free amino acid, protein-bound entry", "M00879": "saturated acid, the formula has a double bond",
    "tddedicoa": "cis,cis there, trans in Recon3D", "ttetddcoa": "cis,cis there, trans in Recon3D",
    "M00285": "HMDB entry also holds brand names of hydroxyprogesterone caproate (Prodrox)",
    "12dgr120": "class name for a single compound", "acgalfuc12gal14acglcgalgluside_hs": "type 1 chain, this one is type 2",
}

AA = {"ala": ("alanyl", "alanine", "C3H7NO2"), "arg": ("arginyl", "arginine", "C6H14N4O2"),
      "asn": ("asparaginyl", "asparagine", "C4H8N2O3"), "asp": ("aspartyl", "aspartate", "C4H7NO4"),
      "cys": ("cysteinyl", "cysteine", "C3H7NO2S"), "gln": ("glutaminyl", "glutamine", "C5H10N2O3"),
      "glu": ("glutamyl", "glutamate", "C5H9NO4"), "gly": ("glycyl", "glycine", "C2H5NO2"),
      "his": ("histidyl", "histidine", "C6H9N3O2"), "ile": ("isoleucyl", "isoleucine", "C6H13NO2"),
      "leu": ("leucyl", "leucine", "C6H13NO2"), "lys": ("lysyl", "lysine", "C6H14N2O2"),
      "met": ("methionyl", "methionine", "C5H11NO2S"), "phe": ("phenylalanyl", "phenylalanine", "C9H11NO2"),
      "pro": ("prolyl", "proline", "C5H9NO2"), "ser": ("seryl", "serine", "C3H7NO3"),
      "thr": ("threonyl", "threonine", "C4H9NO3"), "trp": ("tryptophanyl", "tryptophan", "C11H12N2O2"),
      "tyr": ("tyrosyl", "tyrosine", "C9H11NO3"), "val": ("valyl", "valine", "C5H11NO2")}
# Start of a residue in a Recon3D peptide name, its misspellings included; the longer one first
RESIDUE = (("asparag", "asn"), ("aspart", "asp"), ("glutamin", "gln"), ("glutam", "glu"), ("alan", "ala"), ("argin", "arg"),
           ("cyst", "cys"), ("glyc", "gly"), ("histid", "his"), ("isole", "ile"), ("leuc", "leu"), ("lys", "lys"), ("meth", "met"),
           ("phenylal", "phe"), ("prol", "pro"), ("ser", "ser"), ("threon", "thr"), ("trypt", "trp"), ("tyros", "tyr"), ("val", "val"))

STEMS = {"hept": 7, "non": 9, "dec": 10, "undec": 11, "dodec": 12, "tridec": 13, "tetradec": 14, "pentadec": 15, "hexadec": 16,
         "heptadec": 17, "octadec": 18, "nonadec": 19, "eicos": 20, "heneicos": 21, "docos": 22, "tricos": 23, "tetracos": 24,
         "pentacos": 25, "hexacos": 26, "pent": 5}
OLD_STEMS = {"laur": 12, "myrist": 14, "palmit": 16, "docas": 22, "dodeca": 12}
STEM_OF = {n: s for s, n in STEMS.items()}
MANY = {1: "", 2: "di", 3: "tri", 4: "tetra", 5: "penta", 6: "hexa", 7: "hepta"}


def atoms(formula: str) -> Counter:
    c: Counter = Counter()
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        c[el] += int(n or 1)
    return c


def same(formula: str) -> frozenset:
    """Formula whatever the order it is written in ("C35H56O17P3SN7")."""
    return frozenset(atoms(formula).items())


def peptide_names(base_id: str, name: str, formula: str) -> list[str]:
    ids = [base_id[i:i + 3] for i in range(0, len(base_id), 3)]
    if len(ids) not in (2, 3) or any(i not in AA for i in ids):
        return []
    parts = re.split(r"[ -]+", name.strip().lower())
    read = [next((aa for start, aa in RESIDUE if p.startswith(start)), None) for p in parts]
    if read != ids and name.lower() != base_id:
        return []
    total = Counter({"H": -2 * (len(ids) - 1), "O": -(len(ids) - 1)})
    for i in ids:
        total.update(atoms(AA[i][2]))
    if any(total[e] != atoms(formula)[e] for e in "CNOS"):
        return []
    full = [AA[i][0] for i in ids[:-1]] + [AA[ids[-1]][1]]
    return ["-".join(i.capitalize() for i in ids), "-".join(full), "-".join(f"L-{p}" for p in full),
            "-".join(["H", *(i.capitalize() for i in ids), "OH"])]


def acid(n: int, d: int, end: str) -> str:
    """acid(20, 3, "oyl") = "eicosatrienoyl", acid(23, 0, "oate") = "tricosanoate"."""
    stem = STEM_OF[n]
    return f"{stem}an{end}" if not d else f"{stem}en{end}" if d == 1 else f"{stem}a{MANY[d]}en{end}"


def chain_of(text: str) -> tuple[int, list[str], str] | None:
    """(carbons, double bonds as "9Z" or "9", 3-position group) read from the acyl part of a Recon3D name."""
    s = text.lower().replace("dihomo-gama-linolenoyl", "8z,11z,14z-eicosatrienoyl")
    if re.search(r"methyl|prista|valer|tetrahca|thca|statin|ibup|linol|lauroyl|pool|hydroxy-3-oxo|decadienoyl coenzyme a \(", s):
        return None
    group = ""
    if m := re.match(r"\(?3\(?(?P<c>[sr]?)\)?-?(?:3-)?(?P<g>hydroxy|oxo)-?", s):
        group = ("3S-" if m["c"] == "s" else "3R-" if m["c"] == "r" else "3-") + m["g"]
        s = s[m.end():]
    found = [(m.end() - m.start(), n) for w, n in {**STEMS, **OLD_STEMS}.items() for m in re.finditer(rf"(?<![a-z]){w}|(?<=trans){w}", s)]
    if not found:
        return None
    n = max(found)[1]
    geometry = re.findall(r"cis|trans", s)
    places = [(p, g) for p, g in re.findall(r"(\d+)([ze]?)", s)]
    if "all-cis" in s:
        geometry = ["cis"] * len(places)
    if len(geometry) == len(places) and not any(g for _, g in places):
        places = [(p, "z" if g == "cis" else "e") for (p, _), g in zip(places, geometry)]
    elif geometry:
        return None  # "Trans5,8Tetradecadienoyl": which bond is meant?
    return n, [f"{p}{g.upper()}" for p, g in places], group


def acyl_names(name: str, formula: str) -> tuple[list[str], str] | None:
    """Names of an acyl-CoA or acylcarnitine and its shorthand without positions."""
    m = re.match(r"^(?P<acyl>.+?)[ -]?(?P<kind>coenzyme a|coa|carnitine)(?P<x>\(\d+\))?$", name.strip(), re.I)
    if not m:
        return None
    kind = "CoA" if m["kind"].lower().startswith("co") else "carnitine"
    acyl = m["acyl"].strip(" -")
    chain = chain_of(f"{m['x'][1:-1]}-{acyl}" if m["x"] else acyl)
    if not chain:
        return None
    n, bonds, group = chain
    a = atoms(formula)
    c0, h0, o0 = (21, 30, 17) if kind == "CoA" else (7, 13, 4)
    d = (h0 + 2 * n - a["H"]) // 2 - ("oxo" in group)
    if a["C"] != c0 + n or a["O"] != o0 + bool(group) or (h0 + 2 * n - a["H"]) % 2 or not 0 <= d <= 7 or (bonds and len(bonds) != d):
        return None
    if d and not bonds:
        bonds = []
    groups = [""]
    if group:
        c, g = group.split("-")
        words = ["hydroxy"] if g == "hydroxy" else ["oxo", "keto"]
        groups = [f"{lead}{w}-" for w in words for lead in (["3-"] if c == "3" else [f"({c})-3-", f"3({c[1]})-", f"({c})-"])]
        if c == "3":
            groups += [f"beta-{w}-" for w in words]
    base, sep = acid(n, d, "oyl"), "-" if kind == "CoA" else ""
    geometric = bonds and all(b[-1] in "ZE" for b in bonds)
    places = [f"({','.join(bonds)})-", f"{','.join(bonds)}-"] if bonds else [""] if not d else []
    if geometric:
        numbers = ",".join(b[:-1] for b in bonds)
        places.append("-".join([",".join("cis" if b[-1] == "Z" else "trans" for b in bonds), numbers]) + "-")
        if len(bonds) > 1 and all(b[-1] == "Z" for b in bonds):
            places.append(f"all-cis-{numbers}-")
    out = [f"{g}{p}{base}{sep}{kind}" for g in groups for p in places]
    if n == 20:
        out += [x.replace("eicos", "icos") for x in out]
    short = f"{n}:{d}"
    if not group:
        cls = "CoA" if kind == "CoA" else "CAR"
        if geometric or not d:
            out.append(f"{cls} {short}" + (f"({','.join(bonds)})" if d else ""))
        open_names = [f"{cls} {short}", f"C{short}-{kind}", acid(n, d, "oyl") + sep + kind]
    else:
        open_names = [f"{group[0]}-{group.split('-')[1]}-C{short}-{kind}", f"3-{group.split('-')[1]}{acid(n, d, 'oyl')}{sep}{kind}"]
    return out, "|".join(open_names)


def ester_names(name: str, formula: str) -> tuple[list[str], str] | None:
    if not re.match(r"cholest(?:erol-ester|-5-en-3b)", name, re.I):
        return None
    a = atoms(formula)
    n = a["C"] - 27
    d = (44 + 2 * n - a["H"]) // 2
    tail = re.sub(r"(?i)^cholest(?:erol-ester|-5-en-3b(?:eta)?-yl)", "", name)
    places = re.findall(r"\d+", tail)
    if a["O"] != 2 or n not in STEM_OF or len(places) not in (0, d):
        return None
    fa = acid(n, d, "oate")
    if not d:
        return [f"cholesteryl {fa}", f"cholesterol {fa}", f"CE {n}:0", f"cholesterol ester {n}:0", f"{n}:0 cholesteryl ester"], ""
    out = []
    if places:  # the double bonds of these fatty acids are cis
        z = ",".join(f"{p}Z" for p in places)
        out = [f"cholesteryl {','.join(places)}-{fa}", f"cholesteryl ({z})-{fa}", f"cholesteryl {z}-{fa}", f"CE {n}:{d}({z})"]
    return out, f"CE {n}:{d}|cholesterol ester {n}:{d}|cholesteryl {fa}"


def membrane_lipid_names(name: str) -> tuple[list[str], str] | None:
    if m := re.match(r"Sm \(D(18:[01])/(\d+):(\d)\), Sphingomyelin$", name):
        base, n, d = m[1], int(m[2]), int(m[3])
        out = [f"SM(d{base}/{n}:{d})", f"SM {base};O2/{n}:{d}", f"SM {base};2O/{n}:{d}", f"sphingomyelin (d{base}/{n}:{d})"]
        if n in STEM_OF and not d:
            root = "sphing-4-enine" if base == "18:1" else "sphinganine"
            out += [f"N-{acid(n, 0, 'oyl')}-{root}-1-phosphocholine",
                    f"N-{acid(n, 0, 'oyl')}-D-erythro-{'sphingosyl' if base == '18:1' else 'sphinganyl'}phosphorylcholine"]
        both = f"{18 + n}:{int(base[-1]) + d}"
        return out, f"SM {both}|SM {both};O2|SM(d{both})"
    m = re.search(r"\((?:C|\d*:?)?(\d+:\d)|C(\d+:\d)|Sn1-Lpc \((\d+:\d)|Lpe \((\d+:\d)", name)
    known = {"Octadeca-Trien": "18:3", "Eicosapent": "20:5", "Docosatetra": "22:4", "Docosapent": "22:5", "Docosahex": "22:6",
             "Eicosatri": "20:3", "Dihomo-Linolen": "20:3", "Hexadecen": "16:1"}
    head = "PC" if re.search(r"glycerophosphocholine|lysopc", name, re.I) else "PE" if re.search(r"glycero(?:phospho)?ethanolamine", name, re.I) else ""
    delta = re.search(r"Delta ([\d, ]+)", name)
    if not head or not delta:
        return None
    fa = next((v for k, v in known.items() if k in name), next((g for g in m.groups() if g), "") if m else "")
    places = [p.strip() for p in delta[1].split(",") if p.strip()]
    if not fa or len(places) != int(fa.split(":")[1]):
        return None
    n, d = map(int, fa.split(":"))
    z = ",".join(f"{p}Z" for p in places)
    end = "choline" if head == "PC" else "ethanolamine"
    out = [f"L{head} {fa}({z})/0:0", f"Lyso{head}({fa}({z})/0:0)", f"L{head} {fa}({z})", f"Lyso{head} {fa}({z})", f"{head}({fa}({z})/0:0)"]
    if n in STEM_OF:
        out += [f"1-({z}-{acid(n, d, 'oyl')})-sn-glycero-3-phospho{end}", f"1-({z})-{acid(n, d, 'oyl')}-sn-glycero-3-phospho{end}"]
    return out, f"L{head} {fa}|Lyso{head} {fa}|lysoPhosphatidyl{end} {fa}|L{head} {fa}/0:0"


def curated_names() -> dict[str, list[str]]:
    """Written by Claude from the Recon3D name and formula, not checked by an expert; "a|b" separates names."""
    text = {
        # bile acids
        "ca24g": "cholic acid 24-glucuronide|cholic acid 24-O-glucuronide|CA-24G|cholate 24-glucuronide",
        "dca24g": "deoxycholic acid 24-glucuronide|deoxycholic acid 24-O-glucuronide|DCA-24G|deoxycholate 24-glucuronide",
        "hca24g": "hyocholic acid 24-glucuronide|hyocholic acid 24-O-glucuronide|HCA-24G",
        "hca6g": "hyocholic acid 6-glucuronide|hyocholic acid 6-O-glucuronide|HCA-6G",
        "hdca24g": "hyodeoxycholic acid 24-glucuronide|hyodeoxycholic acid 24-O-glucuronide|HDCA-24G",
        "hdca6g": "hyodeoxycholic acid 6-glucuronide|hyodeoxycholic acid 6-O-glucuronide|HDCA-6G",
        "lca24g": "lithocholic acid 24-glucuronide|lithocholic acid 24-O-glucuronide|LCA-24G",
        "lca3g": "lithocholic acid 3-glucuronide|lithocholic acid 3-O-glucuronide|LCA-3G|lithocholate 3-O-glucuronide",
        "ca3s": "cholate 3-sulfate|cholic acid 3-O-sulfate|CA-3S|3-sulfocholic acid",
        "dca3s": "deoxycholate 3-sulfate|deoxycholic acid 3-O-sulfate|DCA-3S|3-sulfodeoxycholic acid",
        "gca3s": "glycocholate 3-sulfate|glycocholic acid 3-O-sulfate|GCA-3S",
        "gcdca3s": "glycochenodeoxycholate 3-sulfate|glycochenodeoxycholic acid 3-O-sulfate|GCDCA-3S",
        "gdca3s": "glycodeoxycholate 3-sulfate|glycodeoxycholic acid 3-O-sulfate|GDCA-3S",
        "gudca3s": "glycoursodeoxycholate 3-sulfate|glycoursodeoxycholic acid 3-O-sulfate|GUDCA-3S",
        "tcdca3s": "taurochenodeoxycholate 3-sulfate|taurochenodeoxycholic acid 3-O-sulfate|TCDCA-3S",
        "tdca3s": "taurodeoxycholate 3-sulfate|taurodeoxycholic acid 3-O-sulfate|TDCA-3S",
        "tudca3s": "tauroursodeoxycholate 3-sulfate|tauroursodeoxycholic acid 3-O-sulfate|TUDCA-3S",
        "HC02220": "chenodeoxycholic acid sulfate|chenodeoxycholate sulfate|sulfochenodeoxycholic acid",
        "3dhcdchol": "3-dehydrochenodeoxycholic acid|3-oxochenodeoxycholic acid|7alpha-hydroxy-3-oxo-5beta-cholan-24-oic acid",
        "3dhchol": "3-dehydrocholic acid|3-oxocholic acid|7alpha,12alpha-dihydroxy-3-oxo-5beta-cholan-24-oic acid",
        "3dhdchol": "3-dehydrodeoxycholic acid|3-oxodeoxycholic acid|12alpha-hydroxy-3-oxo-5beta-cholan-24-oic acid",
        "3dhlchol": "3-dehydrolithocholic acid|3-oxolithocholic acid|dehydrolithocholic acid|3-oxo-5beta-cholan-24-oic acid",
        "7dhcdchol": "7-dehydrochenodeoxycholic acid|7-ketolithocholic acid|7-oxolithocholic acid|3alpha-hydroxy-7-oxo-5beta-cholan-24-oic acid|nutriacholic acid",
        "7klitchol": "7-ketolithocholic acid|7-oxolithocholic acid|3alpha-hydroxy-7-oxo-5beta-cholan-24-oic acid|nutriacholic acid|7-dehydrochenodeoxycholic acid",
        "7dhchol": "7-dehydrocholic acid|7-ketodeoxycholic acid|7-oxodeoxycholic acid|3alpha,12alpha-dihydroxy-7-oxo-5beta-cholan-24-oic acid",
        "12dhchol": "12-dehydrocholic acid|12-ketochenodeoxycholic acid|12-oxochenodeoxycholic acid|3alpha,7alpha-dihydroxy-12-oxo-5beta-cholan-24-oic acid",
        "icdchol": "isochenodeoxycholic acid|3beta,7alpha-dihydroxy-5beta-cholan-24-oic acid|3beta,7alpha-dihydroxy-5beta-cholanoic acid",
        "isochol": "isocholic acid|3beta,7alpha,12alpha-trihydroxy-5beta-cholan-24-oic acid|3beta,7alpha,12alpha-trihydroxy-5beta-cholanoic acid",
        # lipids whose Recon3D name the rules do not read
        "xolest182_hs": "cholesteryl linoleate|cholesterol linoleate|CE 18:2(9Z,12Z)", "M01489": "cholesteryl vaccenate|cholesteryl cis-vaccenate|CE 18:1(11Z)",
        "xolest226_hs": "cholesteryl docosahexaenoate|CE 22:6(4Z,7Z,10Z,13Z,16Z,19Z)|CE 22:6",
        "peole_hs": "LPE 18:1(9Z)/0:0|LysoPE(18:1(9Z)/0:0)|1-oleoyl-sn-glycero-3-phosphoethanolamine",
        "pelinl_hs": "LPE 18:2(9Z,12Z)/0:0|LysoPE(18:2(9Z,12Z)/0:0)|1-linoleoyl-sn-glycero-3-phosphoethanolamine",
        "pe13_hs": "LPE 13:0/0:0|LysoPE(13:0/0:0)|LPE 13:0|LysoPE 13:0|1-tridecanoyl-sn-glycero-3-phosphoethanolamine",
        "pe17_hs": "LPE 17:0/0:0|LysoPE(17:0/0:0)|LPE 17:0|LysoPE 17:0|1-heptadecanoyl-sn-glycero-3-phosphoethanolamine",
        "pcholeic_hs": "LPC 20:2(11Z,14Z)/0:0|LysoPC(20:2(11Z,14Z)/0:0)|1-(11Z,14Z-eicosadienoyl)-sn-glycero-3-phosphocholine",
        "pcholdoc_hs": "1-docosahexaenoyl-sn-glycero-3-phosphocholine",
        "pchol2linl_hs": "LPC 0:0/18:2(9Z,12Z)|LysoPC(0:0/18:2(9Z,12Z))|2-linoleoyl-sn-glycero-3-phosphocholine",
        "pchol2ste_hs": "LPC 0:0/18:0|LysoPC(0:0/18:0)|2-stearoyl-sn-glycero-3-phosphocholine",
        "CE4808": "isocaproyl-CoA|4-methylvaleryl-CoA", "CE4807": "(2E)-4-methylpent-2-enoyl-CoA|(2E)-4-methylpentenoyl-CoA",
        "M00285": "21-deoxycorticosterone|11beta-hydroxypregn-4-ene-3,20-dione|(11beta)-11-hydroxypregn-4-ene-3,20-dione",
        # sterols: Recon3D lost the Greek letters ("4'-...-3'-Ol")
        "M00954": "4alpha-carboxy-4beta-methyl-5alpha-cholest-8-en-3beta-ol|4alpha-carboxy-4beta-methyl-5alpha-cholesta-8-en-3beta-ol",
        "M00955": "4alpha-carboxy-5alpha-cholesta-8,24-dien-3beta-ol",
        "M00956": "4alpha-carboxy-5alpha-cholest-8-en-3beta-ol|4alpha-carboxy-5alpha-cholesta-8-en-3beta-ol",
        "M00957": "4alpha-formyl-4beta-methyl-5alpha-cholesta-8,24-dien-3beta-ol",
        "M00958": "4alpha-formyl-4beta-methyl-5alpha-cholest-8-en-3beta-ol|4alpha-formyl-4beta-methyl-5alpha-cholesta-8-en-3beta-ol",
        "M00959": "4alpha-formyl-5alpha-cholesta-8,24-dien-3beta-ol",
        "M00961": "4alpha-hydroxymethyl-4beta-methyl-5alpha-cholesta-8,24-dien-3beta-ol",
        "M00962": "4alpha-hydroxymethyl-4beta-methyl-5alpha-cholest-8-en-3beta-ol|4alpha-hydroxymethyl-4beta-methyl-5alpha-cholesta-8-en-3beta-ol",
        "M00963": "4alpha-hydroxymethyl-5alpha-cholesta-8,24-dien-3beta-ol",
        "M00966": "4alpha-methyl-5alpha-cholest-8-en-3-one|4alpha-methyl-5alpha-cholesta-8-en-3-one",
        "M00967": "4alpha-methyl-5alpha-cholest-8-en-3beta-ol|4alpha-methyl-5alpha-cholesta-8-en-3beta-ol",
        "M01077": "5beta-cholestane-3alpha,7alpha,12alpha,24(S)-tetrol|(24S)-5beta-cholestane-3alpha,7alpha,12alpha,24-tetrol",
        "M01076": "5beta-cholestane-3alpha,7alpha,12alpha,24(S),27-pentol",
        # folates
        **{f"10fthf{n}glu": f"10-formyltetrahydrofolate {w}glutamate|10-formyl-THF {w}glutamate|10-formyl-THF-Glu{n}|10-formyltetrahydrofolate-Glu{n}"
           for n, w in ((5, "penta"), (6, "hexa"), (7, "hepta"))},
        **{f"{n}thf": f"tetrahydrofolate {w}glutamate|THF {w}glutamate|{w}glutamyl tetrahydrofolate|THF-Glu{n}|tetrahydrofolate-Glu{n}"
           for n, w in ((5, "penta"), (6, "hexa"), (7, "hepta"))},
        "5dhf": "dihydrofolate pentaglutamate|DHF pentaglutamate|pentaglutamyl dihydrofolate|DHF-Glu5|dihydrofolate-Glu5",
        # small molecules
        "mqn10": "MK-10|vitamin K2(50)|vitamin MK-10", "3ohsebac": "3-hydroxydecanedioic acid|3-hydroxydecanedioate",
        "7ohocata": "7-hydroxycaprylic acid", "4mptnl": "isocaproaldehyde|4-methylvaleraldehyde",
        "6hoxmelatn": "6-hydroxy-N-acetyl-5-methoxytryptamine", "kdnp": "KDN 9-phosphate|KDN-9-P|3-deoxy-D-glycero-D-galacto-2-nonulosonic acid 9-phosphate",
        "udprib": "uridine diphosphate ribose|uridine 5'-diphosphate ribose|uridine diphosphoribose",
        "hexdtr": "7Z,10Z,13Z-hexadecatrienoic acid|(7Z,10Z,13Z)-hexadecatrienoic acid|FA 16:3(7Z,10Z,13Z)|all-cis-7,10,13-hexadecatrienoic acid",
        "eic21114tr": "(2E,11Z,14Z)-eicosatrienoic acid|2E,11Z,14Z-eicosatrienoic acid|FA 20:3(2E,11Z,14Z)",
        "dopa3glcur": "dopamine 3-glucuronide|dopamine 3-O-beta-D-glucuronide|dopamine 3-O-beta-D-glucuronic acid",
        "6hddopaqn": "6-hydroxydopamine p-quinone|6-OHDA quinone", "5cysgly34dhphe": "5-S-cysteinylglycine-L-dopa|5-S-cysteinylglycinyl-dopa",
        "acthr__L": "N-acetylthreonine|N-acetyl-L-threonine", "acleu__L": "N-acetyl-L-leucine|N-acetylleucine",
        "achom__L": "N-acetylhomoserine|N-acetyl-L-homoserine",  # an anion, so not the O-acetyl form
        "diholineth": "N-(8Z,11Z,14Z-eicosatrienoyl)ethanolamine|8Z,11Z,14Z-eicosatrienoyl ethanolamide|NAE 20:3(8Z,11Z,14Z)|N-dihomo-gamma-linolenoylethanolamine",
        "docteteth": "N-(7Z,10Z,13Z,16Z-docosatetraenoyl)ethanolamine|7Z,10Z,13Z,16Z-docosatetraenoyl ethanolamide|adrenoyl ethanolamide|NAE 22:4(7Z,10Z,13Z,16Z)|docosatetraenoyl ethanolamide",
        "CE2872": "3',5'-diiodothyronine|3',5'-T2", "CE5021": "alpha-tocopherol hydroquinone",
        "CE5853": "alpha-carboxyethyl hydroxychroman glucuronide|alpha-carboxyethylhydroxychroman glucuronide",
        "CE5854": "gamma-CEHC glucuronide|gamma-carboxyethyl hydroxychroman glucuronide|gamma-carboxyethylhydroxychroman glucuronide",
        "CE1261": "5-S-cysteinyl-L-dopa|5-S-L-cysteinyl-L-dopa", "CE5867": "Ac-SDKP|N-acetyl-Ser-Asp-Lys-Pro|Ac-Ser-Asp-Lys-Pro|goralatide|seraspenide",
        "CE5868": "N-acetyl-Ser-Asp|Ac-Ser-Asp", "CE7047": "gamma-tocopheroxyl radical", "CE5986": "5-nitro-gamma-tocopherol",
        "CE6230": "15-hydroperoxy-8Z,11Z,13E-eicosatrienoic acid|15-HpETrE", "CE6508": "5-HpEPE|5-hydroperoxyeicosapentaenoic acid",
        "CE4989": "20-hydroxy-10,11-dihydroleukotriene B4|20-hydroxy-10,11-dihydro-LTB4", "CE7079": "LTA5",
        "CE7097": "5-oxo-12(S)-HETE|5-oxo-12S-hydroxy-6E,8Z,10E,14Z-eicosatetraenoic acid",
        "HC02201": "ethacrynic acid glutathione conjugate|S-(ethacrynic acid)glutathione",
        "retfa": "retinyl ester|retinol fatty acid ester|fatty acyl retinol", "11_cis_retfa": "11-cis-retinyl ester",
        "9_cis_retfa": "9-cis-retinyl ester", "clpn_hs": "diphosphatidylglycerol", "phcrm_hs": "N-acylphytosphingosine",
        "sgalside_hs": "sulfatide|3-O-sulfogalactosylceramide|3-O-sulfo-galactosylceramide|galactosylceramide sulfate",
        "fuc14galacglcgalgluside_hs": "Lewis a glycolipid", "fucfucgalacglcgalgluside_hs": "Lewis b glycolipid",
        "fucfuc12gal14acglcgalgluside_hs": "Lewis y glycolipid", "fucgal14acglcgalgluside_hs": "Lewis x glycolipid",
        "cs_a": "chondroitin sulfate A|chondroitin 4-sulfate", "cs_b": "dermatan sulfate|chondroitin sulfate B",
        "cs_c": "chondroitin sulfate C|chondroitin 6-sulfate", "cs_d": "chondroitin sulfate D", "cs_e": "chondroitin sulfate E",
        "cspg_b": "dermatan sulfate proteoglycan|chondroitin sulfate B proteoglycan", "bglc": "beta-glucan", "gum": "guar gum",
        # proteins and particles
        "HC00004": "apolipoprotein A1|apolipoprotein A-I|ApoA-I", "HC00005": "apolipoprotein B100|apolipoprotein B-100|ApoB-100",
        "HC00006": "apolipoprotein C1|apolipoprotein C-I|ApoC-I", "HC00007": "apolipoprotein C2|apolipoprotein C-II|ApoC-II",
        "HC00008": "apolipoprotein C3|apolipoprotein C-III|ApoC-III", "HC00009": "apolipoprotein E",
        "ldl_hs": "LDL|LDL particle", "hdl_hs": "HDL|HDL particle", "idl_hs": "IDL|IDL particle",
        "etfox": "oxidized electron-transfer flavoprotein|electron-transfer flavoprotein (oxidized)|ETF oxidized",
        "etfrd": "reduced electron-transfer flavoprotein|electron-transfer flavoprotein (reduced)|ETF reduced",
        "HC00617": "cytochrome b5 (oxidized)|oxidized cytochrome b5", "HC00619": "cytochrome b5 (reduced)|reduced cytochrome b5",
        # tacrolimus, cyclosporine
        "15dmt": "15-O-desmethyltacrolimus|15-O-demethyltacrolimus|15-desmethyltacrolimus", "13dmt": "13-O-desmethyltacrolimus|13-O-demethyltacrolimus|13-desmethyltacrolimus",
        "31dmt": "31-O-desmethyltacrolimus|31-O-demethyltacrolimus|31-desmethyltacrolimus", "12htacr": "12-hydroxytacrolimus",
        "1513tacr": "13,15-O-didemethyltacrolimus|13,15-didesmethyltacrolimus", "1531tacr": "15,31-O-didemethyltacrolimus|15,31-didesmethyltacrolimus",
        "1331tacr": "13,31-O-didemethyltacrolimus|13,31-didesmethyltacrolimus",
        **{b: f"cyclosporine metabolite {c}|cyclosporin metabolite {c}|{c}" for b, c in (("am1a4ncs", "AM1A4N"), ("am1accs", "AM1Ac"),
           ("am1alcs", "AM1AL"), ("am1c9cs", "AM1c9"), ("am1c4n9cs", "AM1c4N9"), ("am4n9cs", "AM4N9"), ("am19cs", "AM19"))},
        "am1cglc": "cyclosporine metabolite AM1c glucuronide|AM1c glucuronide",
        # gliclazide, midazolam, losartan, nifedipine, oxypurinol
        "4bhglz": "4beta-hydroxygliclazide", "6ahglz": "6alpha-hydroxygliclazide", "7ahglz": "7alpha-hydroxygliclazide",
        "6bhglzglc": "6beta-hydroxygliclazide glucuronide", "7bhglzglc": "7beta-hydroxygliclazide glucuronide",
        "4hmdgluc": "4-hydroxymidazolam glucuronide", "lstnm7": "losartan N2-glucuronide|losartan metabolite M7",
        "lstnm1": "losartan metabolite M1", "lstnm2": "losartan metabolite M2", "lstnm4": "losartan metabolite M4", "lstnm5": "losartan metabolite M5",
        "nfdlac": "nifedipine lactone", "nfdnpy": "dehydronifedipine|nitrophenylpyridine metabolite of nifedipine", "nfdoh": "nifedipine hydroxy metabolite",
        "oxy1rb": "oxipurinol-1-riboside|1-ribosyloxypurinol", "oxy7rb": "oxipurinol-7-riboside|7-ribosyloxypurinol",
        # statins
        "4hatvlac": "4-hydroxyatorvastatin lactone|para-hydroxyatorvastatin lactone|p-hydroxyatorvastatin lactone",
        "2hatvlac": "2-hydroxyatorvastatin lactone|ortho-hydroxyatorvastatin lactone|o-hydroxyatorvastatin lactone",
        "2hatvacidgluc": "2-hydroxyatorvastatin acyl glucuronide|ortho-hydroxyatorvastatin acyl glucuronide",
        "atvacylgluc": "atorvastatin acyl glucuronide", "atvlacgluc": "atorvastatin lactone ether glucuronide", "atvethgluc": "atorvastatin ether glucuronide",
        "tripvs": "pravastatin triol", "3ispvs": "3alpha-isopravastatin|3'alpha-isopravastatin", "3hpvs": "3'(S)-hydroxypravastatin|3'-hydroxypravastatin",
        "6csmv": "6'beta-carboxysimvastatin lactone|6'beta-carboxysimvastatin", "6csmvacid": "6'beta-carboxysimvastatin acid|6'beta-carboxysimvastatin hydroxy acid",
        "35dsmv": "3',5'-dihydrodiol simvastatin|simvastatin 3',5'-dihydrodiol", "6msmv": "6'-exomethylenesimvastatin|6'-exomethylenesimvastatin lactone",
        "6hlvst": "6'beta-hydroxylovastatin|6'beta-hydroxylovastatin lactone", "6hlvstacid": "6'beta-hydroxylovastatin acid|6'beta-hydroxylovastatin hydroxy acid",
        "6hmsmv": "6'beta-hydroxymethylsimvastatin|6'beta-hydroxymethylsimvastatin lactone", "6hmsmvacid": "6'beta-hydroxymethylsimvastatin acid",
        "3hlvst": "3''-hydroxylovastatin|3''-hydroxylovastatin lactone", "3hlvstacid": "3''-hydroxylovastatin acid",
        "6melvst": "6'-exomethylenelovastatin|6'-exomethylenelovastatin lactone", "6melvacid": "6'-exomethylenelovastatin acid",
        "3hsmv": "3'-hydroxysimvastatin|3'-hydroxysimvastatin lactone", "3hsmvacid": "3'-hydroxysimvastatin acid",
        "crvsm1": "cerivastatin metabolite M1|desmethylcerivastatin|demethylcerivastatin", "crvsm23": "cerivastatin metabolite M23|hydroxycerivastatin",
        "crvsm24": "cerivastatin metabolite M24", "crvsm22": "cerivastatin metabolite M22", "crvsm31": "cerivastatin metabolite M31",
        "cvm1gluc": "desmethylcerivastatin glucuronide", "cvm23gluc": "hydroxycerivastatin glucuronide",
        "ptvstm3": "pitavastatin metabolite M3", "ptvstm13": "pitavastatin metabolite M13", "rsvlac": "rosuvastatin lactone|rosuvastatin 5S-lactone",
        "desfvs": "N-deisopropylfluvastatin|N-desisopropylfluvastatin", "thrfvs": "threo-fluvastatin", "tlacfvs": "fluvastatin trans-lactone",
        "fvsgluc": "fluvastatin glucuronide", "fvscoa": "fluvastatin-CoA|fluvastatinyl-CoA",
        # ibuprofen
        "ibup__R": "(R)-ibuprofen|R-(-)-ibuprofen", "ibup__S": "(S)-ibuprofen|S-(+)-ibuprofen|dexibuprofen",
        "ibupcoa__R": "(R)-ibuprofen-CoA|(R)-ibuprofenoyl-CoA", "ibupcoa__S": "(S)-ibuprofen-CoA|(S)-ibuprofenoyl-CoA",
        "1hibup__S": "(S)-1-hydroxyibuprofen|1-hydroxyibuprofen", "1hibupglu__S": "(S)-1-hydroxyibuprofen glucuronide|1-hydroxyibuprofen glucuronide",
        "2hibup__R": "(R)-2-hydroxyibuprofen", "2hibup__S": "(S)-2-hydroxyibuprofen", "2hibupglu__S": "(S)-2-hydroxyibuprofen glucuronide|2-hydroxyibuprofen glucuronide",
        "3hibup__R": "(R)-3-hydroxyibuprofen|3-hydroxyibuprofen", "3hibup__S": "(S)-3-hydroxyibuprofen|3-hydroxyibuprofen",
        "3hibupglu__S": "(S)-3-hydroxyibuprofen glucuronide|3-hydroxyibuprofen glucuronide", "caribup__R": "(R)-carboxyibuprofen|carboxyibuprofen",
        "caribupglu__S": "(S)-carboxyibuprofen glucuronide|carboxyibuprofen glucuronide", "tauribup__S": "(S)-ibuprofen taurine conjugate|ibuprofen taurine conjugate|(S)-ibuprofenoyltaurine",
        # acetaminophen
        "3ohacmp": "3-hydroxyparacetamol", "3meacmp": "3-methoxyparacetamol", "glc3meacp": "3-methoxyacetaminophen glucuronide|3-methoxyparacetamol glucuronide",
        "s3meacmp": "3-methoxyacetaminophen sulfate|3-methoxyparacetamol sulfate", "tmacmp": "3-(methylthio)acetaminophen|3-methylthioacetaminophen|thiomethylacetaminophen|3-(methylthio)paracetamol",
        "gtacmp": "3-(methylthio)acetaminophen glucuronide|thiomethylacetaminophen glucuronide", "stacmp": "3-(methylthio)acetaminophen sulfate|thiomethylacetaminophen sulfate",
        "thsacmp": "thiomethylacetaminophen sulfoxide|3-(methylsulfinyl)acetaminophen", "tsacmgluc": "3-(methylsulfinyl)acetaminophen glucuronide",
        "tsacmsul": "3-(methylsulfinyl)acetaminophen sulfate", "meracmp": "acetaminophen mercapturate|acetaminophen mercapturic acid|3-(N-acetyl-L-cystein-S-yl)acetaminophen|paracetamol mercapturate|N-acetylcysteine-acetaminophen conjugate",
    }
    return {b: t.split("|") for b, t in text.items()}


def why_none(name: str, formula: str) -> str:
    if re.search(r"pool", name, re.I):
        return "pool of many compounds"
    if re.search(r"keratan|heparan|chondroitin|hyaluron|glycogen|starch|dextrin|structure \d", name, re.I):
        return "polysaccharide fragment"
    if re.search(r"complex$|protein|apo|\((?:asn|ser)|asparagine|PA6|peptid|sheath|core \d", name, re.I) or formula in ("X", "XH", "R", "Y", "XY"):
        return "protein-bound or undefined structure"
    if re.search(r"R|X", formula):
        return "glycolipid or lipid class, no other name found"
    return "single compound; only other spellings of its own name, or no reliable name"


def without_wrong_names(v2: dict[str, list[str]], by_id: dict) -> dict[str, list[str]]:
    """v2 without the names of WRONG_CHEBI and WRONG_NAMES (a name that a right ChEBI number has too stays); MOVED_NAMES go to their own entry."""
    ids = {b: {str(c).split(":")[-1] for c in by_id[b].annotations.get("chebi", [])} for b in WRONG_CHEBI}
    names: dict[str, set[str]] = defaultdict(set)
    wanted = set().union(*ids.values())
    with gzip.open(DATA / "chebi_names.tsv.gz", "rt", encoding="utf-8", newline="") as f:
        for row in csv.reader(f, delimiter="\t"):
            if row[1] in wanted:
                names[row[1]].add(name_key(row[-1]))
    out = {}
    for b, ns in v2.items():
        single = WRONG_NAMES.get(b, [])
        bad = {name_key(n) for n in single}
        if b in WRONG_CHEBI:
            assert not (gone := set(WRONG_CHEBI[b]) - ids[b]), (b, gone)
            right = set().union(*(names[i] for i in ids[b] - set(WRONG_CHEBI[b])), {name_key(by_id[b].name), name_key(by_id[b].clean_name)})
            bad |= set().union(*(names[i] for i in WRONG_CHEBI[b])) - right
        if kept := [n for n in ns if single != ["*"] and name_key(n) not in bad]:
            out[b] = kept
    for b, ns in MOVED_NAMES.items():
        have = {name_key(n) for n in out[b]}
        out[b] = out[b] + [n for n in ns if name_key(n) not in have]
    return out


def main() -> None:
    mets = load_recon3d(DATA / "Recon3D.json")
    by_id = {m.base_id: m for m in mets}
    v2_file: dict[str, list[str]] = json.loads((DATA / "recon3d_synonyms_v2.json").read_text(encoding="utf-8"))
    v2 = without_wrong_names(v2_file, by_id)
    formula = {m.base_id: heavy_formula(m.formula) for m in mets}
    todo = [m for m in mets if m.base_id not in v2]

    taken: dict[str, set[str]] = defaultdict(set)
    isomers: dict[str, set[str]] = defaultdict(set)
    for m in mets:
        for n in {m.name, m.clean_name, *builtin_synonyms(m.clean_name), *v2.get(m.base_id, [])}:
            taken[name_key(n)].add(m.base_id)
            isomers[stereo_free_key(n)].add(m.base_id)
    new: dict[str, dict[str, tuple[str, str]]] = defaultdict(dict)
    dropped: Counter = Counter()

    def add(b: str, name: str, source: str) -> None:
        key = name_key(name)
        if not key or not usable(name) or b in taken.get(key, ()):
            return
        if taken.get(key):
            dropped[f"{source}: name of another metabolite"] += 1
        elif any(formula[x] != formula[b] for x in isomers.get(stereo_free_key(name), ())):
            dropped[f"{source}: name of a metabolite with another formula"] += 1
        elif open_isomer(name) and isomers.get(stereo_free_key(name), set()) - {b}:
            dropped[f"{source}: isomer left open"] += 1
        else:
            new[b].setdefault(key, (name, source))

    # 1. The ids VMH gives
    plain, hmdb, chebi = id_table(by_id), defaultdict(set), defaultdict(set)
    open_ids = {m.base_id for m in todo if m.base_id not in REJECTED and "pool" not in m.name.lower()}
    with (EXT / "vmh_metabolites.tsv").open(encoding="utf-8", errors="replace", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            b = plain.get(plain_id(r["abbreviation"]))
            if b in open_ids:
                if x := re.sub(r"\D", "", r["hmdb"] or ""):
                    hmdb[f"HMDB{x.zfill(7)}"].add(b)
                if x := re.sub(r"\D", "", r["cheBlId"] or ""):
                    chebi[x].add(b)
    hmdb = {k: v - {"ps_hs"} for k, v in hmdb.items()}  # HMDB0014291 is one compound, not the class
    with (EXT / "mnx_chem_xref.tsv").open(encoding="utf-8", errors="replace") as f:
        rows = [p for ln in f if ln.startswith(tuple(f"{db}:" for db in (*MNX, "bigg.metabolite")))
                and len(p := ln.rstrip("\n").split("\t")) == 3]
    compound = {p[0].split(":", 1)[1]: p[1] for p in rows if p[0].startswith("bigg.metabolite:")}
    rows = [p for p in rows if not p[0].startswith("bigg.metabolite:")]
    with Pool(8) as pool:
        keys = pool.map(keys_of, [p[2] for p in rows], chunksize=2000)
    owners: dict[str, set[str]] = defaultdict(set)
    main_of: dict[str, set[str]] = defaultdict(set)
    for (_, mnx, _), ks in zip(rows, keys):
        for i, (_, key) in enumerate(ks):
            if key:
                owners[key].add(mnx)
                if i == 0:
                    main_of[key].add(mnx)
    for (src, mnx, _), ks in zip(rows, keys):
        db, x = src.split(":", 1)
        for b in (hmdb if db == "hmdb" else chebi if db == "CHEBI" else {}).get(x, ()):
            coa = "P3S" in by_id[b].formula
            for n, key in ks:
                if re.search(r"-isomer$", n) or coa and not re.search(r"coa\b|coenzyme a\b", n, re.I):
                    dropped["vmh_id: other isomer or not a CoA"] += 1
                elif key and (len(owners[key]) == 1 or main_of[key] == {mnx}):
                    add(b, n, "vmh_id")

    # 2. Rules. A shorthand that leaves the positions open needs a formula that no other lipid of the class has
    classes = {"coa": r"coenzyme a|coa\b", "carnitine": r"carnitine", "ester": r"cholest.*(?:ester|-yl \(|yl )|cholesteryl",
               "sm": r"sphingomyelin|\bsm \(", "lyso": r"lysopc|lpc|lpe|lyso|glycero(?:phospho)?(?:choline|ethanolamine)"}
    peers: Counter = Counter()
    for m in mets:
        for c, rx in classes.items():
            if any(re.search(rx, n, re.I) for n in (m.name, *v2.get(m.base_id, [])[:5])):
                peers[(c, same(m.formula))] += 1
    for m in todo:
        b, name = m.base_id, m.name.strip()
        for n in peptide_names(b, name, m.formula):
            add(b, n, "peptide")
        for c, made in (("carnitine" if "carnitine" in name.lower() else "coa", acyl_names(name, m.formula)),
                        ("ester", ester_names(name, m.formula)),
                        ("sm" if "Sphingomyelin" in name else "lyso", membrane_lipid_names(name))):
            if made:
                for n in made[0]:
                    add(b, n, "lipid")
                if made[1] and peers[(c, same(m.formula))] <= 1:
                    for n in made[1].split("|"):
                        add(b, n, "lipid")

    # 3. Clean-up. Recon3D has some compounds twice (cholesteryl linoleate): v2 knows the other entry by its MetaNetX compound
    holders: dict[str, set[str]] = defaultdict(set)
    for x, mnx in compound.items():
        if x in by_id:
            holders[mnx].add(x)
    def clean_up() -> None:
        for b, d in new.items():
            for key, (n, _) in list(d.items()):
                if set().union(*(holders.get(c, set()) for c in owners.get(key, ()))) - {b} - set(new):
                    del d[key]
                    dropped["MetaNetX gives it to another Recon3D metabolite"] += 1

        # A new name on several metabolites stays only if it is the same compound (formula, hydrogens included)
        who: dict[str, set[str]] = defaultdict(set)
        for b, d in new.items():
            for key in d:
                who[key].add(b)
        for key, bs in who.items():
            if len({same(by_id[b].formula) for b in bs}) > 1:
                for b in bs:
                    del new[b][key]
                dropped["two metabolites with different formulas"] += 1
        for b in [b for b, d in new.items() if not d]:
            del new[b]

    # The dictionary is finished before Claude's names are looked at, so it does not depend on them
    clean_up()
    out = {m.base_id: v2.get(m.base_id) or [n for n, _ in new[m.base_id].values()] for m in mets if m.base_id in v2 or m.base_id in new}
    ruled = {(b, key) for b, d in new.items() for key in d}

    # 4. Claude's names, held to the same rules, in a file of their own
    claude = curated_names()
    assert not (bad := [b for b in claude if b not in by_id]), bad
    for m in todo:
        if g := re.match(r"^(?:Ganglioside )?(G[ADMPQT]\d\w*(?: ?alpha)?) +\((?:homo sapiens)\)", m.name.strip(), re.I):
            claude[m.base_id] = [f"ganglioside {g[1]}", *claude.get(m.base_id, [])]
    for b, names in claude.items():
        if b not in v2:
            for n in names:
                add(b, n, "claude")
    clean_up()
    assert ruled <= {(b, key) for b, d in new.items() for key in d}, "a Claude name removed a rule name"
    by_claude = {m.base_id: ns for m in todo if (ns := [n for n, s in new.get(m.base_id, {}).values() if s == "claude"])}

    (DATA / "recon3d_synonyms_v3.json").write_text(json.dumps(out, ensure_ascii=False), encoding="utf-8")
    (DATA / "recon3d_names_claude.json").write_text(json.dumps(by_claude, ensure_ascii=False, indent=1), encoding="utf-8")
    (EXT / "recon3d_synonyms_v3.sources.json").write_text(
        json.dumps({b: {n: s for n, s in d.values()} for b, d in new.items()}, ensure_ascii=False, indent=0), encoding="utf-8")
    left = Counter()
    with (ROOT / "results" / "synonyms_v3_missing.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["bigg_id", "recon3d_name", "formula", "why_no_other_name"])
        for m in todo:
            if m.base_id not in out:
                left[why := "names by Claude only (--claude-names)" if m.base_id in by_claude else why_none(m.name, m.formula)] += 1
                w.writerow([m.base_id, " ".join(m.name.split()), m.formula, why])

    # Check: a made name that RefMet knows must have the same formula there
    with (EXT / "refmet.csv").open(encoding="utf-8", errors="replace", newline="") as f:
        refmet = {name_key(r["refmet_name"]): r["formula"] for r in csv.DictReader(f, skipinitialspace=True) if r["formula"]}
    agree, differs = 0, []
    for b, d in new.items():
        for key, (n, s) in d.items():
            if s == "vmh_id":
                continue
            if key in refmet:
                agree += (ok := heavy_formula(refmet[key]) == formula[b])
                if not ok:
                    differs.append((b, by_id[b].name, n, s, by_id[b].formula, refmet[key]))
    print(f"v2: {len(v2_file)} metabolites, {sum(len(set(ns) - set(v2.get(b, []))) for b, ns in v2_file.items())} names of other compounds taken out | v3: {len(out)} of {len(mets)}, {sum(map(len, out.values()))} names; new names:",
          dict(Counter(s for d in new.values() for _, s in d.values())))
    print("metabolites by source:", {s: sum(any(x == s for _, x in d.values()) for d in new.values()) for s in ("vmh_id", "peptide", "lipid", "claude")})
    print("still without:", dict(left), "\ndropped:", dict(dropped))
    print(f"made names known to RefMet: {agree + len(differs)}, other formula: {len(differs)}")
    for x in differs:
        print("  ", *x, sep=" | ")


if __name__ == "__main__":
    main()
