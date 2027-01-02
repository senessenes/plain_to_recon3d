"""This project and Metabolitics against the map of the tumour atlas (CAMP, 15 cohorts) that a colleague made with Claude.

  bash data/external/tumor_atlas/download_all.sh           # the colleague's package: map, cohorts, models (0.5 GB)
  .venv/bin/python scripts/eval/compare_claude_map.py run      # our model on the 2,114 names of the map; also with --recon bigg
  .venv/bin/python scripts/eval/compare_claude_map.py metabolitics   # Metabolitics on the same names (asks RefMet for new ones)
  .venv/bin/python scripts/eval/compare_claude_map.py report   # results/claude_map_comparison.{json,csv}
  .venv/bin/python scripts/eval/compare_claude_map.py lipid_rules   # answers of "Plain-to-Recon + lipid rules v2", a file of its own

The comparison is about Plain-to-Recon without the lipid rules (--no-lipid-rules). The class table of these rules was made with
the help of Claude and corrected on this very map, so with them the two methods would not be independent.

Right answers come from database numbers, never from the name or from either method. Kinds of numbers:
  hmdb, kegg   the numbers in the atlas (sheet metanno)
  comp_id      Metabolon's compound number, linked to Recon3D by the group behind Recon3D (metabolon_crossmatch.xlsx)
  pubchem      the PubChem number of that compound number
A link is "known" if at least two kinds point to the same entry (the rule of the colleague's README); "weak" = one kind.
Recon3D holds some compounds twice; records with the same name, or listed in data/recon3d_301_twins.csv, count as one. In some GBM files the numbers were themselves
looked up from the names.

Names without a known link cannot be judged that way. There an answer is checked by formula only: if it differs from the formula
of the measured compound (structure in Metabolon's table, RefMet by HMDB/KEGG number), the answer is surely wrong; if it agrees,
it may still be an isomer. For answers that agree, the structures are compared too (same_structure): InChIKey or InChI, L/D and
other stereo differences ignored. Some "other" there are only differences between the databases (e.g. AMP), for every method.

The colleague's own key came later as a file (KEY): their_key() scores all methods with it, with the listed entry only ("strict"),
with all its double entries ("double"), with those that the check calls the same compound ("same"), and with the wrong entries of the
key corrected as well ("corrected": the better entry, or the name is left out if the model has none).

The map was cleaned with such numbers afterwards, so its raw answer (field "claude") is judged, not the cleaned "entry".
"ours" = our model with all compounds of Recon3D 3.01 (default since 2 January 2027, a change made after the first run of
this comparison), "ours_bigg" = with those of the BiGG version only. The ids of BiGG are carried over to 3.01, to Human-GEM by
the Recon3D id in Human-GEM's own table and to KEGG by the KEGG number of the Recon3D entry.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import argparse
import csv
import json
import re
from collections import Counter, defaultdict

from plain_to_recon.recon_loader import load_recon_version
from scripts.data.build_expert_testsets import EXT, plain_id, read_xlsx
from scripts.eval.compare_pancancer import POOLS, hmdb, kegg

ATLAS = EXT / "tumor_atlas"
LIPID_RULES = EXT / "compare_methods" / "inputs" / "plain_to_recon_lipid_rules_v2.csv"  # v1: without the formula check, acylcarnitines and fatty acids
OURS = {"bigg": EXT / "tumor_atlas_ours.csv", "3.01": EXT / "tumor_atlas_ours_301.csv"}
METABOLITICS = EXT / "tumor_atlas_metabolitics.csv"
MODELS = ("recon", "humangem", "kegg")
# The colleague's answer key (known_links_answer_key.csv, received on 2 January 2027; not part of the package)
KEY = ATLAS / "known_links_answer_key.csv"
KEY_MODEL = {"recon": "Recon3D 3.01", "humangem": "Human-GEM 2.2.0", "kegg": "KEGG"}
# Its double entries and right answers, checked with Claude Science on 2 January 2027 (Recon3D and Human-GEM only, no expert)
PAIRS, MISMATCH = ATLAS / "double_entries_checked.csv", ATLAS / "correct_entry_mismatches.csv"


def rows(path: Path, delimiter: str = ",", **kw) -> list[dict]:
    with path.open(encoding="utf-8", errors="replace", newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter, **kw))


def the_map() -> dict[str, dict]:
    return json.loads((ATLAS / "metabolite_map.json").read_text(encoding="utf-8"))["metabolites"]


def run(version: str) -> None:
    from reconcile import Reconciler

    rec, names = Reconciler(curation=False, recon=version, lipid_rules=False, formula_check=False), sorted(the_map())
    with OURS[version].open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "ours", "p", "reasons", "in_dictionary"])
        for n, r in zip(names, rec.match(names)):
            w.writerow([n, r.base_id or "", f"{r.probability:.4f}", "; ".join(r.review_reasons), rec.evidence.lookup(n) or ""])
    print(len(names), "names")


def run_lipid_rules() -> None:
    """name, entry as in the other files of compare_methods.py; label says which entries are exact (MATCHED)."""
    from reconcile import Reconciler

    names, over = list(the_map()), carry_over(recon301(), {})["recon"]
    results = Reconciler(curation=False).match(names)
    with LIPID_RULES.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "entry", "label"])
        w.writerows([n, (over.get(r.base_id) or [""])[0] if r.base_id else "", r.status] for n, r in zip(names, results))
    print(LIPID_RULES.relative_to(ROOT), dict(Counter(r.status for r in results)))


def run_metabolitics() -> None:
    from scripts.eval.compare_metabolitics import base, metabolitics

    names = sorted(the_map())
    with METABOLITICS.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "ours", "step"])  # "ours": the column report() reads the answer of every method from
        for n, (b, step) in zip(names, metabolitics(names)):
            w.writerow([n, base(b) or "", step])
    print(len(names), "names")


def recon301() -> dict[str, dict]:
    """{id without compartment: name, hmdb, kegg, pubchem} from the SBML file and the VMH table."""
    out: dict[str, dict] = {}
    text = (ATLAS / "data/models/Recon3D_3.01/Recon3D_301.xml").read_text(encoding="utf-8")
    for part in re.split(r"(?=<species )", text)[1:]:
        head = part.split(">", 1)[0]
        if not (i := re.search(r' id="M_(.+?)__91__\w+__93__"', head)):
            continue
        part = part.split("</listOfSpecies>")[0]
        d = out.setdefault(i[1], {"name": re.search(r' name="([^"]*)"', head)[1], "hmdb": set(), "kegg": set(), "pubchem": set(), "formula": set(), "charge": 0})
        d["formula"] |= set(re.findall(r'chemicalFormula="([^"]*)"', head))
        d["charge"] = max(d["charge"], *(abs(int(c)) for c in re.findall(r'fbc:charge="(-?\d+)"', head)), 0)
        d["hmdb"] |= {h for x in re.findall(r"identifiers\.org/hmdb/([^\"]+)", part) for h in hmdb(x)}
        d["kegg"] |= {k for x in re.findall(r"identifiers\.org/kegg\.compound/([^\"]+)", part) for k in kegg(x)}
        d["pubchem"] |= set(re.findall(r"identifiers\.org/pubchem\.compound/(\d+)", part))
    for r in rows(EXT / "vmh_metabolites.tsv", "\t", quoting=csv.QUOTE_NONE):
        if d := out.get(r["abbreviation"]):
            d["hmdb"] |= hmdb(r["hmdb"])
            d["kegg"] |= kegg(r["keggId"])
            d["pubchem"] |= set(re.findall(r"\d+", r["pubChemId"]))
            d["formula"].add(r["chargedFormula"].strip("'"))
    return out


def human_gem() -> dict[str, dict]:
    out: dict[str, dict] = {}
    for r in rows(ATLAS / "data/models/Human-GEM_2.2.0/metabolites.tsv", "\t"):
        d = out.setdefault(r["metsNoComp"], {"hmdb": set(), "kegg": set(), "pubchem": set(), "recon": set()})
        d["hmdb"] |= hmdb(r["metHMDBID"])
        d["kegg"] |= kegg(r["metKEGGID"])
        d["pubchem"] |= set(re.findall(r"\d+", r["metPubChemID"]))
        d["recon"] |= {plain_id(x) for x in re.split(r"[;|]", r["metRecon3DID"]) if x}
    return out


def numbers(names: dict[str, dict]) -> tuple[dict[str, dict[str, set]], dict[str, set]]:
    """{name: {hmdb, kegg, comp_id}} over all cohorts, {name: cohorts}."""
    key = {n.strip().lower(): k for k, v in names.items() for n in (*v["aliases"], *v["name_in_cohort"].values())}
    key |= {k.strip().lower(): k for k in names}
    num = {k: {"hmdb": set(), "kegg": set(), "comp_id": set()} for k in names}
    where = defaultdict(set)
    for folder in sorted((ATLAS / "data/cohorts").iterdir()):
        for r in read_xlsx(folder / "metabolites.xlsx")["metanno"]:
            if k := key.get(r.get("name", "").strip().lower()):
                where[k].add(folder.name)
                num[k]["hmdb"] |= hmdb(r.get("H_HMDB", ""))
                num[k]["kegg"] |= kegg(r.get("H_KEGG", ""))
                num[k]["comp_id"] |= set(re.findall(r"\d+", r.get("H_MetabolonID", "")))
    return num, where


def reference(num: dict[str, dict[str, set]], recon: dict, gem: dict) -> dict[str, dict[str, Counter]]:
    """{model: {name: {entry: kinds of numbers that point to it}}}"""
    expert = {r["COMP_ID"]: r for r in read_xlsx(EXT / "metabolon_crossmatch.xlsx")["Chemical Annotation"]}
    index = {m: {k: defaultdict(set) for k in ("hmdb", "kegg", "pubchem")} for m in ("recon", "humangem")}
    for m, table in (("recon", recon), ("humangem", gem)):
        for entry, d in table.items():
            for k in index[m]:
                for x in d[k]:
                    index[m][k][x].add(entry)
    by_plain = defaultdict(set)
    for b in recon:
        by_plain[plain_id(b)].add(b)
    gem_of = defaultdict(set)
    for g, d in gem.items():
        for p in d["recon"]:
            gem_of[p].add(g)
    kegg_of = defaultdict(set)  # HMDB number -> KEGG numbers, by the entries of both models
    for d in (*recon.values(), *gem.values()):
        for h in d["hmdb"]:
            kegg_of[h] |= d["kegg"]
    out = {m: {} for m in MODELS}
    for name, n in num.items():
        ex = [expert[c] for c in n["comp_id"] if c in expert]
        vmh = {plain_id(v) for e in ex for v in re.split(r"[,/;| ]+", e.get("VMH ID", "")) if v}
        pub = {p for e in ex for p in re.findall(r"\d+", e.get("PUBCHEM", ""))}
        for m in ("recon", "humangem"):
            found = {"hmdb": {e for x in n["hmdb"] for e in index[m]["hmdb"].get(x, ())},
                     "kegg": {e for x in n["kegg"] for e in index[m]["kegg"].get(x, ())},
                     "pubchem": {e for x in pub for e in index[m]["pubchem"].get(x, ())},
                     "comp_id": {e for p in vmh for e in (by_plain if m == "recon" else gem_of).get(p, ())}}
            out[m][name] = Counter(e for es in found.values() for e in es if e not in POOLS)
        # Metabolon's own list and the atlas give the same KEGG number: one kind
        found = [n["kegg"] | {k for e in ex for k in kegg(e.get("KEGG", ""))}, {k for h in n["hmdb"] for k in kegg_of.get(h, ())},
                 {k for p in vmh for b in by_plain.get(p, ()) for k in recon[b]["kegg"]},
                 {k for x in pub for m, t in (("recon", recon), ("humangem", gem)) for e in index[m]["pubchem"].get(x, ()) for k in t[e]["kegg"]}]
        out["kegg"][name] = Counter(k for ks in found for k in ks)
    return out


def twins() -> dict[str, set[str]]:
    """{id: all ids of 3.01 or BiGG for the same compound}"""
    group: dict[str, set[str]] = {}
    for r in rows(ROOT / "data" / "recon3d_301_twins.csv"):
        g = group.get(r["id_301"], {r["id_301"]}) | group.get(r["id_used"], {r["id_used"]})
        group |= {b: g for b in g}
    return group


def carry_over(recon: dict, gem: dict) -> dict[str, dict[str, list[str]]]:
    """{model: {our Recon3D id: entries of that model}}"""
    plain = defaultdict(list)
    for b in sorted(recon):
        plain[plain_id(b)].append(b)
    of_recon = defaultdict(list)
    for g in sorted(gem):
        for p in gem[g]["recon"]:
            of_recon[p].append(g)
    out = {m: {} for m in MODELS}
    same = twins()
    for m in load_recon_version("3.01"):
        b = m.base_id
        r = [b] if b in recon else sorted(same[b] & set(recon)) if same.get(b, set()) & set(recon) else plain.get(plain_id(b), [])
        out["recon"][b] = r
        ids = [*(r or [b]), *sorted(same.get(b, ()))]
        out["humangem"][b] = list(dict.fromkeys(g for x in ids for g in of_recon.get(plain_id(x), ())))
        out["kegg"][b] = sorted({k for x in r for k in recon[x]["kegg"]} or {k for x in m.annotations.get("kegg.compound", []) for k in kegg(x)})
    return out


def atoms(formula: str) -> tuple[tuple, int]:
    """(all atoms but H, number of H)"""
    c: Counter = Counter()
    for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        c[e] += int(n or 1)
    h = c.pop("H", 0)
    return tuple(sorted(c.items())), h


def compound_formulas(num: dict[str, dict[str, set]]) -> dict[str, set[str]]:
    expert = {r["COMP_ID"]: r.get("INCHISTRING", "").split("/") for r in read_xlsx(EXT / "metabolon_crossmatch.xlsx")["Chemical Annotation"]}
    refmet = defaultdict(set)
    with (EXT / "refmet.csv").open(encoding="utf-8") as f:
        for r in csv.DictReader(line.lstrip() for line in f):
            for x in hmdb(r["hmdb_id"]) | kegg(r["kegg_id"]):
                refmet[x].add(r["formula"])
    out = {}
    for n, d in num.items():
        own = {expert[c][1] for c in d["comp_id"] if len(expert.get(c, [])) > 1 and "." not in expert[c][1]}
        out[n] = own or {f for x in d["hmdb"] | d["kegg"] for f in refmet.get(x, ())}
    return out


def by_formula(formulas: set[str], answer: dict) -> str:
    """agrees, differs or unknown; up to two H are left to the charge"""
    have = [atoms(f) for f in answer["formula"] if f and not re.search(r"R(?![a-z])|X(?![a-z])|FULL", f)]
    if not have or not formulas:
        return "unknown"
    return "agrees" if any(a == b and abs(h - i) <= max(2, answer["charge"]) for a, h in map(atoms, formulas) for b, i in have) else "differs"


def no_stereo(inchi: str) -> tuple[str, str]:
    """(bonds between the heavy atoms, places of the H) of an InChI"""
    part = {x[0]: x[1:] for x in reversed(inchi.split("/")[2:]) if x[:1] in ("c", "h")}
    return part.get("c", ""), part.get("h", "")


def structures(num: dict[str, dict[str, set]], recon: dict, over: dict) -> tuple[dict[str, set], dict[str, set]]:
    """Structures of the measured names and of the Recon3D entries: first block of the InChIKey (str), no_stereo(InChI) (tuple)."""
    entry, name = defaultdict(set), defaultdict(set)
    text = (ATLAS / "data/models/Recon3D_3.01/Recon3D_301.xml").read_text(encoding="utf-8")
    for part in re.split(r"(?=<species )", text)[1:]:
        if i := re.search(r' id="M_(.+?)__91__\w+__93__"', part.split(">", 1)[0]):
            entry[i[1]] |= {no_stereo(x) for x in re.findall(r'(InChI=[^"<]+)"', part.split("</listOfSpecies>")[0])}
    for r in rows(EXT / "vmh_metabolites.tsv", "\t", quoting=csv.QUOTE_NONE):
        if "InChI=" in (r["inchiString"] or ""):
            entry[r["abbreviation"]].add(no_stereo(r["inchiString"].strip("\"' ")))
        entry[r["abbreviation"]] |= set(re.findall(r"\b([A-Z]{14})-[A-Z]{10}-[A-Z]\b", r["inchiKey"] or ""))
    for m in load_recon_version("bigg"):
        for e in over["recon"][m.base_id]:
            entry[e] |= {k[:14] for k in m.annotations.get("inchi_key", [])}
    for r in rows(ATLAS / "data/models/Human-GEM_2.2.0/metabolites.tsv", "\t"):
        for x in re.split(r"[;|]", r["metRecon3DID"]):
            if x and r["metInChI"].startswith("InChI="):
                entry[plain_id(x)].add(no_stereo(r["metInChI"]))
    refmet = defaultdict(set)
    with (EXT / "refmet.csv").open(encoding="utf-8") as f:
        for r in csv.DictReader(line.lstrip() for line in f):
            for x in hmdb(r["hmdb_id"]) | kegg(r["kegg_id"]):
                if r["inchi_key"]:
                    refmet[x].add(r["inchi_key"][:14])
    expert = {r["COMP_ID"]: r for r in read_xlsx(EXT / "metabolon_crossmatch.xlsx")["Chemical Annotation"]}
    for n, d in num.items():
        for r in (expert.get(c, {}) for c in d["comp_id"]):
            name[n] |= {r["INCHIKEY"][:14]} if r.get("INCHIKEY") else set()
            name[n] |= {no_stereo(r["INCHISTRING"])} if r.get("INCHISTRING", "").startswith("InChI=") else set()
        name[n] = name[n] or {k for x in d["hmdb"] | d["kegg"] for k in refmet.get(x, ())}
    return name, {e: entry[e] - {("", "")} for e in recon}


def same_structure(a: set, b: set) -> str:
    """same, bonds (same bonds, H or double bond elsewhere), other or unknown"""
    if a & b:
        return "same"
    if {x[0] for x in a if isinstance(x, tuple)} & {x[0] for x in b if isinstance(x, tuple)}:
        return "bonds"
    return "other" if {type(x) for x in a} & {type(x) for x in b} else "unknown"


def score(names: list[str], answer: dict[str, str], accepted: dict[str, set]) -> dict:
    given = [n for n in names if answer.get(n)]
    return {"names": len(names), "given": len(given), "right": sum(answer[n] in accepted[n] for n in given)}


def their_key(m: str, given: dict[str, dict[str, str]]) -> dict:
    """Every method against the colleague's own key."""
    key = [r for r in rows(KEY) if r["model"] == KEY_MODEL[m]]
    listed = {r["name"]: {r["correct_entry"]} for r in key}
    double = {r["name"]: listed[r["name"]] | set(re.findall(r"[^|;, ]+", r["double_entries"])) for r in key}
    same = {n: set(v) for n, v in listed.items()}
    for r in rows(PAIRS):
        if r["model"] == KEY_MODEL[m] and r["verdict"] == "same":
            same[r["name"]].add(r["other_entry"])
    corrected = dict(same)
    for r in rows(MISMATCH):
        if r["model"] == KEY_MODEL[m] and r["problem"] != "cannot be confirmed":
            better = set(re.findall(r"MAM\d+|mi1p_D", r["better_entry"]))
            # inositol 1-phosphate: the entry of the key stays right too, it fits if the L numbering is meant
            corrected[r["name"]] = better | (same[r["name"]] if "mi1p_D" in better else set())
    corrected = {n: v for n, v in corrected.items() if v}
    points = lambda a, acc: {"names": len(acc), "given": sum(bool(a[n]) for n in acc), "right": sum(a[n] in acc[n] for n in acc)}
    return {"model": m, "group": "key of the colleague", **{who: {rule: points(a, acc) for rule, acc in (
        ("strict", listed), ("double", double), ("same", same), ("corrected", corrected))} for who, a in given.items()}}


def report() -> None:
    names = the_map()
    answers = {"ours": {r["name"]: r for r in rows(OURS["3.01"])}, "ours_bigg": {r["name"]: r for r in rows(OURS["bigg"])},
               "metabolitics": {r["name"]: r for r in rows(METABOLITICS)}}
    ours, same = answers["ours"], twins()
    recon, gem = recon301(), human_gem()
    num, where = numbers(names)
    ref, over = reference(num, recon, gem), carry_over(recon, gem)
    bigg = {e for m in load_recon_version("bigg") for x in over["recon"][m.base_id] for e in (x, *same.get(x, ()))}
    print(f"Recon3D 3.01: {len(recon)} compounds, {len(bigg)} of them in the BiGG version; BiGG ids without one in 3.01: "
          f"{sum(not v for v in over['recon'].values())}")
    print("names with numbers", sum(any(n.values()) for n in num.values()), "| names found in the cohorts", len(where))
    result, table = [], {n: {"name": n, "class": v["class"], "cohorts": "|".join(sorted(where[n]))} for n, v in names.items()}
    for m in MODELS:
        known = {n: {e for e, k in c.items() if k >= 2} for n, c in ref[m].items()}
        if m == "recon":
            same_name = defaultdict(set)
            for b, d in recon.items():
                same_name[plain_id(d["name"])].add(b)
            one = lambda e: {t for x in (e, *same.get(e, ())) if x in recon for t in same_name[plain_id(recon[x]["name"])]}
            known = {n: {t for e in es for t in one(e)} for n, es in known.items()}
        weak = {n: known[n] or set(c) for n, c in ref[m].items()}
        theirs = {n: v[m]["claude"] or "" for n, v in names.items()}
        given = {"claude_map": theirs}
        for who, a in answers.items():
            given[who] = {n: (over[m].get(b) or ["no entry for " + b])[0] if (b := a[n]["ours"]) else "" for n in names}
        mine = given["ours"]
        result.append(their_key(m, given))
        print(result[-1])
        strong = [n for n in names if known[n]]
        groups = {"known": (strong, known), "weak included": ([n for n in names if weak[n]], weak)}
        if m == "recon":
            groups["known, in the BiGG version"] = ([n for n in strong if known[n] & bigg], known)
            groups["known, only in 3.01"] = ([n for n in strong if not known[n] & bigg], known)
            groups["known, name not in our dictionary"] = ([n for n in strong if not ours[n]["in_dictionary"]], known)
        for c in sorted({c for w in where.values() for c in w}):
            groups["cohort " + c] = ([n for n in strong if c in where[n]], known)
        for g, (ns, acc) in groups.items():
            points = {who: score(ns, a, acc) for who, a in given.items()}
            both = Counter((theirs[n] in acc[n], mine[n] in acc[n]) for n in ns)
            result.append({"model": m, "group": g, **points, "only_claude_right": both[True, False], "only_ours_right": both[False, True]})
            print(f"{m:8s} {g:50s} n={len(ns):4d} | " + " | ".join(f"{w}: found {100 * p['right'] / max(1, len(ns)):5.1f}% right "
                  f"{100 * p['right'] / max(1, p['given']):5.1f}% ({p['given'] - p['right']} not)" for w, p in points.items()) + f" | only map {both[True, False]}, only ours {both[False, True]}")
        print(f"{m}: our answers without an entry there: {sum(v.startswith('no entry') for v in mine.values())}")
        if m == "recon":
            formulas, (measured, entries) = compound_formulas(num), structures(num, recon, over)
            rest = [n for n in names if not known[n]]
            for who, answer in (("claude_map", {n: theirs[n] if names[n][m]["relation"] != "class" else "" for n in rest}), ("ours", mine), ("ours_bigg", given["ours_bigg"]),
                                ("metabolitics", given["metabolitics"])):
                check = {n: by_formula(formulas[n], recon[answer[n]]) for n in rest if answer[n] in recon}
                shape = {n: same_structure(measured[n], entries[answer[n]]) for n, c in check.items() if c == "agrees"}
                result.append({"model": m, "group": "no known link, formula check", "method": who, "names": len(rest), **Counter(check.values()),
                               "structure_if_agrees": Counter(shape.values())})
                print("   structure where the formula agrees:", dict(Counter(shape.values())))
                print(f"{m}: {who} on the {len(rest)} names without a known link (answers with a whole class left out): {dict(Counter(check.values()))}")
                for n, c in check.items():
                    if who != "ours_bigg":
                        table[n] |= {who + "_formula": c, who + "_structure": shape.get(n, "")}
        for n in names:
            v = names[n][m]
            table[n] |= {m + "_known": "|".join(sorted(known[n])), m + "_weak": "|".join(sorted(weak[n] - known[n])), m + "_map": theirs[n],
                         m + "_map_relation": v["relation"], m + "_ours": mine[n], m + "_metabolitics": given["metabolitics"][n]}
    for n, r in table.items():
        for who in (w + x for w in ("claude_map", "ours", "metabolitics") for x in ("_formula", "_structure")):
            r[who] = r.pop(who, "")
        r |= {"our_recon_id": ours[n]["ours"], "our_p": ours[n]["p"], "our_warning": ours[n]["reasons"], "metabolitics_recon_id": answers["metabolitics"][n]["ours"], "metabolitics_step": answers["metabolitics"][n]["step"],
              "our_recon_id_bigg_only": answers["ours_bigg"][n]["ours"], "in_our_dictionary": "yes" if ours[n]["in_dictionary"] else ""}
    (ROOT / "results" / "claude_map_comparison.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
    with (ROOT / "results" / "claude_map_comparison.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, next(iter(table.values())).keys())
        w.writeheader()
        w.writerows(table.values())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "metabolitics", "report", "lipid_rules"])
    ap.add_argument("--recon", choices=list(OURS), default="3.01", help="run: the Recon3D version our model searches in")
    a = ap.parse_args()
    run(a.recon) if a.cmd == "run" else {"metabolitics": run_metabolitics, "report": report, "lipid_rules": run_lipid_rules}[a.cmd]()
