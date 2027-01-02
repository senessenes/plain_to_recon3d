"""The compounds that Recon3D 3.01 has and the BiGG version (data/Recon3D.json) lacks, and dictionary v5.

  bash data/external/tumor_atlas/download_all.sh        # Recon3D_301.xml (GitHub, VirtualMetabolicHuman/Recon)
  .venv/bin/python scripts/data/fetch_external.py --only vmh refmet metanetx
  .venv/bin/python scripts/data/build_recon301.py

  -> data/recon3d_301_extra.json   the added compounds, laid out like Recon3D.json
  -> data/recon3d_301_twins.csv    compounds of 3.01 that were not added because the list has them under another id
  -> data/recon3d_synonyms_v5.json v4 (less the names of two isomers that 3.01 has on their own) plus [code, name, other names] of every added compound

A compound of 3.01 is a twin if its formula agrees (hydrogens: up to the charge) and its name is the Recon3D name or a
listed name of the other, or both are the same MetaNetX compound. Adding it would leave every name of that compound open between two ids.

Names of the added compounds: VMH's full name, the names MetaNetX 4.5 lists for its VMH id (HMDB, ChEBI, LIPID MAPS,
SwissLipids; only if RefMet does not give the compound another formula) and the lipid and peptide names of
build_synonyms_v3.py. The rules are those of v2: a name that belongs to another metabolite, to several MetaNetX
compounds, or that leaves open which of two isomers is meant, is dropped. So is a name that ChEBI gives to other
compounds only (VMH calls L-iditol "Mannitol"), and the name of one lipid on the record of a pool or a class. KEGG names, the tumour atlas map and
Metabolon's table are not used: they are what the results are measured with.
"""

from __future__ import annotations

import csv
import html
import json
import re
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from plain_to_recon.name_evidence import _CHAIN_RE, CHEBI_NAMES, _as_written, _read_chebi, load_synonyms, name_key, stereo_free_key
from plain_to_recon.nomenclature import builtin_synonyms
from plain_to_recon.recon_loader import clean_recon_name, load_recon3d
from scripts.data.build_expert_testsets import EXT, plain_id
from scripts.data.build_synonyms_v2 import DATA, MNX, _PROTEIN, geometry, keys_of, open_isomer, usable
from scripts.data.build_synonyms_v3 import acyl_names, atoms, ester_names, membrane_lipid_names, peptide_names, same

XML = EXT / "tumor_atlas/data/models/Recon3D_3.01/Recon3D_301.xml"
# The same compound under another id, seen by reading (the names are written differently): 3.01 -> BiGG
SAME = {"Lcystin": "cysi__L", "guln": "guln__L", "yvite": "gtocophe", "CE0469": "gluala", "CE5654": "13_cis_oretn",
        "C08276": "3mtp", "M00684": "3mtp",  # BiGG writes the formula of the acid in the name, but not in the formula
        "M02767": "pcollg5hlys", "M00208": "dhlpro", "M00209": "lpro"}  # the same protein residue, drawn differently
# One compound in MetaNetX, but another isomer, tautomer or sugar chain by their names in Recon3D (read one by one)
NOT_SAME = {"CE1279", "CE2963", "CE5318", "CE5319", "CE5326", "CE5327", "CE5328", "CE5456", "CE5594", "CE5754",
            "CE5756", "CE5775", "HC02223", "M02162", "M02163", "M02194", "M03162"}


def species() -> dict[str, dict]:
    """{id: name, formula, charge, compartments} of Recon3D 3.01."""
    out: dict[str, dict] = {}
    for tag in re.findall(r"<species (?!metaid=\"\")[^>]*>", XML.read_text(encoding="utf-8")):
        get = lambda k: html.unescape(m[1]) if (m := re.search(rf' {k}="([^"]*)"', tag)) else ""
        if i := re.match(r"M_(.+?)__91__(\w+?)__93__$", get("id")):
            d = out.setdefault(i[1], {"name": get("name"), "formula": get("fbc:chemicalFormula"), "charge": int(get("fbc:charge") or 0), "in": []})
            d["in"].append(i[2])
    return out


def formula_agrees(a: str, b: str, charge: int = 0) -> bool:
    x, y = atoms(a), atoms(b)
    h = abs(x.pop("H", 0) - y.pop("H", 0))
    return bool(x) and +x == +y and h <= max(2, abs(charge))


def main() -> None:
    old = load_recon3d(DATA / "Recon3D.json")
    by_id = {m.base_id: m for m in old}
    plain = {plain_id(b) for b in by_id}
    r301 = species()
    new = {b: d for b, d in sorted(r301.items()) if b not in by_id and plain_id(b) not in plain}
    with (EXT / "vmh_metabolites.tsv").open(encoding="utf-8", errors="replace", newline="") as f:
        vmh = {r["abbreviation"]: r for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)}

    wanted = tuple(f"{db}:" for db in (*MNX, "bigg.metabolite", "vmhmetabolite"))
    with (EXT / "mnx_chem_xref.tsv").open(encoding="utf-8", errors="replace") as f:
        rows = [p for ln in f if ln.startswith(wanted) and len(p := ln.rstrip("\n").split("\t")) == 3]
    compound = {db: {p[0].split(":", 1)[1]: p[1] for p in rows if p[0].startswith(db + ":")} for db in ("bigg.metabolite", "vmhmetabolite")}
    of_old, of_new = compound["bigg.metabolite"], compound["vmhmetabolite"]
    rows = [(*p[0].split(":", 1), p[1], p[2]) for p in rows if not p[0].startswith(("bigg.metabolite:", "vmhmetabolite:"))]

    # 1. Twins
    v4 = load_synonyms(DATA / "recon3d_synonyms_v4.json")
    by_name, by_listed, by_compound = defaultdict(list), defaultdict(list), defaultdict(list)
    for m in old:
        for n in {m.name, m.clean_name}:
            by_name[name_key(n)].append(m.base_id)
        for n in v4[m.base_id][2:]:
            by_listed[name_key(n)].append(m.base_id)
        if m.base_id in of_old:
            by_compound[of_old[m.base_id]].append(m.base_id)
    twins: dict[str, tuple[str, str]] = {}
    formula = {m.base_id: m.formula for m in old}
    charge = {b: d["charge"] for b, d in new.items()}
    for b in sorted(new, key=lambda b: (new[b]["formula"] == "X", bool(re.match(r"(?:M|CE|HC|C|CN|R)\d+$", b)), b)):  # formula known, then a speaking id before a number
        d = new[b]
        if b in SAME:
            twins[b] = (SAME[b], "read")
            continue
        for why, ids in (("same name", by_name[name_key(d["name"])]), ("listed name", by_listed[name_key(d["name"])] if b not in NOT_SAME else []),
                         ("same MetaNetX compound", by_compound.get(of_new.get(b), []) if b not in NOT_SAME else [])):
            hit = [x for x in ids if formula_agrees(formula[x], d["formula"], d["charge"]) or d["formula"] in (formula[x], "X")]
            if hit:
                twins[b] = (hit[0], why)
                break
        else:
            formula[b] = d["formula"]
            by_name[name_key(d["name"])].append(b)
            if b in of_new:
                by_compound[of_new[b]].append(b)
    added = {b: d for b, d in new.items() if b not in twins}

    # 2. The compounds. ChEBI and HMDB numbers come from the MetaNetX compound
    numbers: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    for db, x, mnx, _ in rows:
        numbers[mnx][db].add(x)
    with (EXT / "refmet.csv").open(encoding="utf-8", errors="replace", newline="") as f:
        refmet = {}
        for r in csv.DictReader(f, skipinitialspace=True):
            refmet |= {("CHEBI", r["chebi_id"].strip()): r["formula"], ("hmdb", r["hmdb_id"].strip()): r["formula"]}
    other = set()
    for b, d in added.items():
        known = [refmet[k] for db in ("CHEBI", "hmdb") for x in numbers[of_new.get(b)][db] if refmet.get(k := (db, x))]
        if known and "R" not in re.sub(r"R[a-z]", "", d["formula"]) and not any(formula_agrees(f, d["formula"], d["charge"]) for f in known):
            other.add(b)  # MetaNetX links the id to a compound with another formula
    entries = []
    for b, d in added.items():
        note = {"bigg.metabolite": [b]}
        if b in of_new and b not in other:
            note["metanetx.chemical"] = [of_new[b]]
            if c := numbers[of_new[b]]["CHEBI"]:
                note["chebi"] = sorted(f"CHEBI:{x}" for x in c)
            if h := numbers[of_new[b]]["hmdb"]:
                note["hmdb"] = sorted(h)
        for c in d["in"]:
            entries.append({"id": f"{b}_{c}", "name": d["name"], "compartment": c, "charge": d["charge"], "formula": d["formula"], "annotation": note})
    (DATA / "recon3d_301_extra.json").write_text(json.dumps({"id": "Recon3D_3.01_extra", "metabolites": entries}, ensure_ascii=False), encoding="utf-8")
    with (DATA / "recon3d_301_twins.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id_301", "name_301", "formula_301", "id_used", "name_used", "formula_used", "why"])
        for b, (x, why) in sorted(twins.items()):
            w.writerow([b, new[b]["name"], new[b]["formula"], x, by_id[x].name if x in by_id else new[x]["name"], formula[x], why])

    # 3. Names. The dictionary had given the names of two added isomers to the other isomer
    own = {name_key(added[b]["name"]): b for b in NOT_SAME & set(added)}
    moved = {b: [n for n in ns[2:] if name_key(n) in own] for b, ns in v4.items() if any(name_key(n) in own for n in ns[2:])}
    v4 = {b: [*ns[:2], *(n for n in ns[2:] if n not in moved.get(b, ()))] for b, ns in v4.items()}
    name_of = {**{m.base_id: m.name for m in old}, **{b: d["name"] for b, d in added.items()}}
    taken, isomers, with_geometry = defaultdict(set), defaultdict(set), defaultdict(set)
    for b, n0 in name_of.items():
        clean = clean_recon_name(n0, formula[b])
        for n in {n0, clean, *builtin_synonyms(clean), *v4.get(b, [])[2:]}:
            taken[name_key(n)].add(b)
            isomers[stereo_free_key(n)].add(b)
        for g in geometry(n0):
            with_geometry[(same(formula[b]), *g)].add(b)
    names: dict[str, dict[str, tuple[str, str]]] = defaultdict(dict)
    dropped: Counter = Counter()

    chebi, chebi_names, _, _ = _read_chebi(CHEBI_NAMES, frozenset())
    wide = {b for b, d in added.items() if re.search(r"pool|extraction|formation|\b(?:ld|vldl)\b", d["name"], re.I) or re.search(r"R(?![a-z])|X(?![a-z])|FULL", d["formula"])}
    one_lipid = re.compile(r"\d+:\d|hexadec|octadec|palmit|stear|ole[oi]|myrist|eico|icos", re.I)

    def elsewhere(b: str, name: str, key: str) -> bool:
        """ChEBI has this name, but not for the compound that b is linked to."""
        mine = numbers[of_new.get(b)]["CHEBI"]
        called = {c for c in chebi.get(key, ()) if any(_as_written(n) == _as_written(name) for n in chebi_names[c])}
        return bool(mine and called) and not called & mine

    def add(b: str, name: str, source: str) -> None:
        name = name.strip("'\" ")
        key = name_key(name)
        free = stereo_free_key(name)
        if not key or not usable(name) or b in taken.get(key, ()):
            return
        if taken.get(key):
            dropped["name of another metabolite"] += 1
        elif elsewhere(b, name, key):
            dropped["name of another compound in ChEBI"] += 1
        elif b in wide and (_CHAIN_RE.search(name) or one_lipid.search(name)) and not one_lipid.search(name_of[b]):
            dropped["one lipid, record of a pool or class"] += 1
        elif _PROTEIN.search(name_of[b]) and not _PROTEIN.search(name):
            dropped["free molecule, protein-bound entry"] += 1
        elif any(not formula_agrees(formula[x], formula[b], charge.get(b, 0)) for x in isomers.get(free, ()) if x != b):
            dropped["name of a metabolite with another formula"] += 1
        elif any(with_geometry.get((same(formula[b]), *g), set()) - {b} for g in geometry(name) - geometry(name_of[b])):
            dropped["cis/trans form of another metabolite"] += 1
        elif open_isomer(name) and isomers.get(free, set()) - {b}:
            dropped["isomer left open"] += 1
        else:
            names[b].setdefault(key, (name, source))

    for b in added:
        r = vmh[b]
        if formula_agrees(r["chargedFormula"].strip("'"), formula[b], charge[b]):
            add(b, html.unescape(r["fullName"]), "vmh")
    with Pool(12) as pool:
        keys = pool.map(keys_of, [p[3] for p in rows], chunksize=4000)
    owners, main_of, bases = defaultdict(set), defaultdict(set), defaultdict(list)
    for (_, _, mnx, _), ks in zip(rows, keys):
        for i, (_, key) in enumerate(ks):
            if key:
                owners[key].add(mnx)
                if i == 0:
                    main_of[key].add(mnx)
    for b in added:
        if b in of_new and b not in other:
            bases[of_new[b]].append(b)
    for (db, _, mnx, _), ks in zip(rows, keys):
        for b in bases.get(mnx, ()):
            for n, key in ks:
                if key and (len(owners[key]) == 1 or main_of[key] == {mnx}):
                    add(b, n, MNX[db])
                elif key:
                    dropped["name of several compounds"] += 1

    classes = {"coa": r"coenzyme a|coa\b", "carnitine": r"carnitine", "ester": r"cholest.*(?:ester|-yl \(|yl )|cholesteryl",
               "sm": r"sphingomyelin|\bsm \(", "lyso": r"lysopc|lpc|lpe|lyso|glycero(?:phospho)?(?:choline|ethanolamine)"}
    peers = Counter((c, same(formula[b])) for b, n in name_of.items() for c, rx in classes.items()
                    if any(re.search(rx, x, re.I) for x in (n, *v4.get(b, [])[2:7])))
    for b, d in added.items():
        name = d["name"].strip()
        for n in peptide_names(b, name, d["formula"]):
            add(b, n, "peptide")
        for c, made in (("carnitine" if "carnitine" in name.lower() else "coa", acyl_names(name, d["formula"])),
                        ("ester", ester_names(name, d["formula"])),
                        ("sm" if "Sphingomyelin" in name else "lyso", membrane_lipid_names(name))):
            for n in made[0] if made else ():
                add(b, n, "lipid")
            if made and made[1] and peers[(c, same(d["formula"]))] <= 1:
                for n in made[1].split("|"):
                    add(b, n, "lipid")

    # A new name on several added compounds stays with none of them
    who = defaultdict(set)
    for b, ns in names.items():
        for key in ns:
            who[key].add(b)
    for key, bs in who.items():
        if len(bs) > 1:
            dropped["two added compounds"] += 1
            for b in bs:
                del names[b][key]

    v5 = {**v4, **{b: [b, d["name"], *(n for n, _ in names[b].values())] for b, d in added.items()}}
    (DATA / "recon3d_synonyms_v5.json").write_text(json.dumps(v5, ensure_ascii=False), encoding="utf-8")
    (EXT / "recon3d_synonyms_v5.sources.json").write_text(
        json.dumps({b: {n: s for n, s in ns.values()} for b, ns in names.items() if ns}, ensure_ascii=False, indent=0), encoding="utf-8")
    print(f"Recon3D 3.01: {len(r301)} compounds | not in the BiGG version: {len(new)} | twins: {len(twins)} {dict(Counter(w for _, w in twins.values()))} | added: {len(added)}")
    print(f"linked to a compound with another formula in MetaNetX, no names taken: {len(other)} {sorted(other)[:12]}")
    print("names by source:", dict(Counter(s for ns in names.values() for _, s in ns.values())), "| added compounds with another name:", sum(bool(ns) for ns in names.values()))
    print("dropped:", dict(dropped), "| taken from the other isomer:", moved)
    clash = [(b, d["name"], [(x, name_of[x]) for x in sorted(taken[name_key(d["name"])] - {b})]) for b, d in added.items() if taken[name_key(d["name"])] - {b}]
    print(f"added compounds whose own name is also a name of another metabolite: {len(clash)}")
    for c in clash:
        print("  ", *c, sep=" | ")


if __name__ == "__main__":
    main()
