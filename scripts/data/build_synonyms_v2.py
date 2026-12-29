"""Synonym dictionary v2: the linked ChEBI names (v1) plus names from other expert-curated sources.

  .venv/bin/python scripts/data/fetch_external.py --only vmh refmet metanetx
  .venv/bin/python scripts/data/build_synonyms_v2.py          # -> data/recon3d_synonyms_v2.json (+ .sources.json)

Sources and how a name reaches a Recon3D metabolite:
  chebi_v1    data/recon3d_chebi_synonyms.json, unchanged
  vmh         full name in VMH, the database of the Recon3D authors; same metabolite id AND the same
              formula (VMH has given a few ids, such as CE5126, to another compound since)
  refmet      RefMet standard name; joined by ChEBI / HMDB / LIPID MAPS id or InChIKey AND the same formula
  hmdb, chebi, lipidmaps, swisslipids
              names in MetaNetX 4.5 (chem_xref) for the compound that carries the BiGG id
KEGG and BioCyc rows of MetaNetX are not used: their licenses do not allow it, and KEGG names are
training and test material here.

A name that the sources give to several MetaNetX compounds is dropped, unless it is the main name of
this one and of no other. A name that leaves the isomer open ("DL-Serine", "Xylulose") is dropped if
Recon3D has more than one of the isomers, and any name that is, D/L and R/S aside, the name of a metabolite
with another formula. A name of a free molecule is not given to a protein-bound entry ("5-Hydroxylysine" is
not "Procollagen 5-hydroxy-L-lysine"). A name with a numbered cis/trans ("4-oxo-13-cis-retinoate") is dropped if
another metabolite of the same formula, hydrogens included, has it in its own Recon3D name and this one has not.
A name that v1 or Recon3D itself gives to another metabolite is dropped too.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from plain_to_recon.name_evidence import MAX_NAME, descriptors, name_key, stereo_free_key
from plain_to_recon.nomenclature import builtin_synonyms
from plain_to_recon.recon_loader import load_recon3d
from plain_to_recon.review_policy import heavy_formula
from scripts.data.build_expert_testsets import id_table, plain_id

DATA = ROOT / "data"
EXT = DATA / "external"
MNX = {"hmdb": "hmdb", "CHEBI": "chebi", "lipidmaps": "lipidmaps", "slm": "swisslipids"}
_JUNK = re.compile(r"^(?:secondary/obsolete|[A-Z]{14}-[A-Z]{10}|InChI=|\d[\d\-.]*$)|^\W*$")

_PROTEIN = re.compile(r"protein|procollagen|residue|\bapo|enzyme(?! a)", re.I)

_GEOMETRY = re.compile(r"(?<![\w,.])(\d+)-?(cis|trans)(?![a-z])|(?<![a-z])(cis|trans)-(\d+)(?![\d,])", re.I)


def geometry(name: str) -> set[tuple[str, str]]:
    """Numbered double-bond geometry: "13-cis-...", "cis-13-..." -> {("13", "cis")}."""
    return {(m[1] or m[4], (m[2] or m[3]).lower()) for m in _GEOMETRY.finditer(name)}


def usable(name: str) -> bool:
    return 3 <= len(name) <= MAX_NAME and not _JUNK.search(name) and bool(re.search(r"[A-Za-z]{2}", name))


def open_isomer(name: str) -> bool:
    return not descriptors(name) or bool(re.search(r"(?<![A-Za-z])(?:DL|rac)-|±|\+/-", name))


def keys_of(names: str) -> list[tuple[str, str]]:
    return [(n, name_key(n) if usable(n) else "") for n in names.split("||")]


def main() -> None:
    mets = load_recon3d(DATA / "Recon3D.json")
    by_id = {m.base_id: m for m in mets}
    formula = {m.base_id: heavy_formula(m.formula) for m in mets}
    v1: dict[str, list[str]] = json.loads((DATA / "recon3d_chebi_synonyms.json").read_text(encoding="utf-8"))

    own_geometry = {m.base_id: geometry(m.name) | geometry(m.clean_name) for m in mets}
    with_geometry: dict[tuple, set[str]] = defaultdict(set)  # (full formula, "13", "cis") -> metabolites
    for m in mets:
        for g in own_geometry[m.base_id]:
            with_geometry[(m.formula, *g)].add(m.base_id)
    isomers: dict[str, set[str]] = defaultdict(set)  # name without D/L, R/S... -> metabolites
    taken: dict[str, set[str]] = defaultdict(set)  # name key -> metabolites that already have the name
    for m in mets:
        for n in {m.name, m.clean_name, *builtin_synonyms(m.clean_name), *v1.get(m.base_id, [])}:
            taken[name_key(n)].add(m.base_id)
            isomers[stereo_free_key(n)].add(m.base_id)
    new: dict[str, dict[str, tuple[str, str]]] = defaultdict(dict)  # base id -> key -> (name, source)
    dropped = Counter()

    def add(base_id: str, name: str, source: str) -> None:
        key = name_key(name)
        if not key or not usable(name):
            return
        if taken.get(key, set()) - {base_id}:
            dropped["belongs to another metabolite in v1"] += 1
        elif _PROTEIN.search(by_id[base_id].name) and not _PROTEIN.search(name):
            dropped["free molecule, protein-bound entry"] += 1
        elif any(formula[b] != formula[base_id] for b in isomers.get(stereo_free_key(name), ())):
            dropped["name of a metabolite with another formula"] += 1
        elif any(with_geometry.get((by_id[base_id].formula, *g), set()) - {base_id}
                 for g in geometry(name) - own_geometry[base_id]):
            dropped["cis/trans form of another metabolite"] += 1
        elif open_isomer(name) and isomers.get(stereo_free_key(name), set()) - {base_id}:
            dropped["isomer left open"] += 1
        elif base_id not in taken.get(key, ()):
            new[base_id].setdefault(key, (name, source))

    # 1. VMH
    plain = id_table(by_id)
    with (EXT / "vmh_metabolites.tsv").open(encoding="utf-8", errors="replace", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            b = plain.get(plain_id(r["abbreviation"]))
            if b and heavy_formula(r["chargedFormula"].strip("'").replace("FULLR", "R")) != formula[b]:
                dropped["other formula in VMH"] += 1
            elif b:
                add(b, r["fullName"].strip("'\" "), "vmh")

    # 2. RefMet
    index: dict[tuple[str, str], set[str]] = defaultdict(set)
    norm = {"chebi": lambda x: x.replace("CHEBI:", ""), "hmdb": lambda x: re.sub(r"^HMDB0*", "", x),
            "lipidmaps": str, "inchi_key": str}
    for m in mets:
        for db, fn in norm.items():
            for x in m.annotations.get(db, []):
                index[(db, fn(x))].add(m.base_id)
    with (EXT / "refmet.csv").open(encoding="utf-8", errors="replace", newline="") as f:
        for r in csv.DictReader(f, skipinitialspace=True):
            hits = Counter(b for db, col in (("chebi", "chebi_id"), ("hmdb", "hmdb_id"), ("lipidmaps", "lipidmaps_id"),
                                             ("inchi_key", "inchi_key")) if r.get(col)
                           for b in index.get((db, norm[db](r[col].strip())), ()))
            for b in hits:
                if heavy_formula(r["formula"]) == formula[b]:
                    add(b, r["refmet_name"], "refmet")

    # 3. MetaNetX: first which compound each BiGG id is, then all names of all compounds
    compound: dict[str, str] = {}
    owners: dict[str, set[str]] = defaultdict(set)  # name key -> compounds
    main_of: dict[str, set[str]] = defaultdict(set)  # ... for which it is a source's main name
    names: list[tuple[str, str, str, str]] = []
    want: set[str] = set()
    with (EXT / "mnx_chem_xref.tsv").open(encoding="utf-8", errors="replace") as f:
        wanted = tuple(f"{db}:" for db in (*MNX, "bigg.metabolite"))
        lines = [ln.rstrip("\n").split("\t") for ln in f if ln.startswith(wanted)]
    for src, mnx, _ in (p for p in lines if len(p) == 3):
        db, x = src.split(":", 1)
        if db == "bigg.metabolite" and x in by_id:
            compound[x] = mnx
    want = set(compound.values())
    rows = [(src.split(":", 1)[0], mnx, desc) for src, mnx, desc in (p for p in lines if len(p) == 3)]
    rows = [r for r in rows if r[0] in MNX]
    with Pool(8) as pool:
        all_keys = pool.map(keys_of, [desc for _, _, desc in rows], chunksize=2000)
    for (db, mnx, _), keys in zip(rows, all_keys):
        for i, (n, key) in enumerate(keys):
            if key:
                owners[key].add(mnx)
                if i == 0:
                    main_of[key].add(mnx)
                if mnx in want:
                    names.append((mnx, n, key, MNX[db]))
    bases: dict[str, list[str]] = defaultdict(list)
    for b, mnx in compound.items():
        bases[mnx].append(b)
    for mnx, n, key, source in names:
        if len(owners[key]) > 1 and main_of[key] != {mnx}:
            dropped["name of several compounds"] += 1
            continue
        for b in bases[mnx]:
            add(b, n, source)

    # New names can also collide with each other: "9,12-octadecadienoic acid" for linoelaidic acid only. A name that
    # all of them carry stays: the name check then reports it as shared (duplicate entries of Recon3D).
    for b, names_ in new.items():
        for n, _ in names_.values():
            isomers[stereo_free_key(n)].add(b)
    late: list[tuple[str, str]] = []
    for b, names_ in new.items():
        for key, (n, _) in list(names_.items()):
            same = {x for x in isomers[stereo_free_key(n)] if formula[x] == formula[b]}
            if open_isomer(n) and any(x != b and x not in taken.get(key, ()) and key not in new.get(x, {}) for x in same):
                late.append((b, key))
    for b, key in late:
        del new[b][key]
        dropped["isomer left open"] += 1

    out, sources = {}, {}
    for m in mets:
        b = m.base_id
        ns = [*v1.get(b, []), *(n for n, _ in new.get(b, {}).values())]
        if ns:
            out[b] = ns
        if new.get(b):
            sources[b] = {n: s for n, s in new[b].values()}
    (DATA / "recon3d_synonyms_v2.json").write_text(json.dumps(out, ensure_ascii=False), encoding="utf-8")
    (EXT / "recon3d_synonyms_v2.sources.json").write_text(json.dumps(sources, ensure_ascii=False), encoding="utf-8")
    print(f"v1: {len(v1)} metabolites, {sum(map(len, v1.values()))} names")
    print(f"v2: {len(out)} metabolites, {sum(map(len, out.values()))} names; new by source:",
          dict(Counter(s for d in new.values() for _, s in d.values())))
    print("metabolites with new names by source:", {s: sum(any(x == s for _, x in d.values()) for d in new.values())
                                                    for s in ("vmh", "refmet", "hmdb", "chebi", "lipidmaps", "swisslipids")})
    print("dropped:", dict(dropped), "| Recon3D ids found in MetaNetX:", len(compound))


if __name__ == "__main__":
    main()
