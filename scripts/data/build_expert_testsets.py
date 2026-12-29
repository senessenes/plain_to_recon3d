"""Test sets whose name -> Recon3D link was made by metabolic-modelling experts, not by our dictionaries.

  .venv/bin/python scripts/data/fetch_external.py --only metapd nutrition humangem metabolon vmh
  .venv/bin/python scripts/data/build_expert_testsets.py

metapd      metabolite names reported by Parkinson studies, linked to VMH ids by the group behind
            Recon3D (Thiele / Fleming; COBRA.papers 2024_metaPD, npj Parkinson's Disease 2024)
nutrition   nutrient names of the USDA (US) and Frida (Denmark) food tables, linked to VMH ids by the
            same group (COBRA.papers 2025_nutritionToolbox)
metabolon   metabolite names of the Metabolon laboratory, linked to VMH ids by the group behind Recon3D, partly by
            hand and cross-checked from two sides (COBRA.tutorials, metaboAnnotator). Metabolon gives the structure
            too: label_check says where it contradicts the label (CONTRADICTED), new_name = 1 marks names
            for which no other test set has an answer. An empty VMH cell is not proof that Recon3D lacks the metabolite.
humangem    metabolite names of Human-GEM, linked to Recon3D ids by its curators (SysBioChalmers, CC BY 4.0)

VMH and BiGG write the same Recon3D ids differently (glc_D / glc__D); they are joined by the letters and
digits alone, which is unambiguous but for one pair (csa / cs_a, left out).
accepted_base_ids holds the experts' metabolite and Recon3D entries with the same MetaNetX id
(Recon3D has some compounds twice). recon_id_by_expert is the experts' own choice.
label_status: in_recon | not_in_recon (the experts found no id, or one that Recon3D does not have).

Output: data/external/expert_<set>.csv, same columns as data/real_test.csv plus two.
"""

from __future__ import annotations

import csv
import re
import struct
import sys
import xml.etree.ElementTree as ET
import zipfile
import zlib
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import yaml

from plain_to_recon.name_evidence import name_key
from plain_to_recon.recon_loader import load_recon3d

EXT = ROOT / "data" / "external"
FIELDS = ["query", "accepted_base_ids", "label_source", "database_identifier", "label_status", "n_studies", "studies",
          "recon_id_by_expert", "same_as_recon_name"]
# Metabolon labels that name another compound than the structure in the same row; settled before any result was seen
CONTRADICTED = {
    "3-hydroxybutyrate (BHBA)": "CE5126 is pristanoyl-CoA",
    "docosadioate (C22-DC)": "M00021 is docosadienoic acid (one acid group, two double bonds)",
    "andro steroid monosulfate C19H28O6S (1)*": "androsterone sulfate is C19H30O5S",
    "epiandrosterone sulfate": "dheas is dehydroepiandrosterone sulfate",
    "pregnenediol sulfate (C21H34O5S)*": "prgnlones is pregnenolone sulfate",
    "o-cresol sulfate": "pcs is p-cresol sulfate",
    "2-methylbutyrylcarnitine (C5)": "ivcrn is isovalerylcarnitine",
    "docosapentaenoate (n6 DPA; 22:5n6)": "clpnd is the n3 isomer",
    "glycohyocholate": "gchola is glycocholate",
    "N-delta-acetylornithine": "acorn is N2-acetylornithine",
    "1H-indole-7-acetic acid": "ind3ac is indole-3-acetate",
    "sphingomyelin (d18:0/18:0, d19:0/17:0)*": "sphmyln18118_hs is d18:1/18:0",
    "1-methylhistidine": "3mhis is 3-methylhistidine",
    "ribitol": "xylt is xylitol; ribitol is rbt",
}
_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def plain_id(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", s.lower())


def id_table(base_ids) -> dict[str, str]:
    """Letters and digits of an id -> Recon3D base id, where that is unambiguous."""
    seen: dict[str, list[str]] = defaultdict(list)
    for b in base_ids:
        seen[plain_id(b)].append(b)
    return {k: v[0] for k, v in seen.items() if len(v) == 1}


def read_xlsx(path: Path) -> dict[str, list[dict[str, str]]]:
    """{sheet name: rows as dicts}, using the cell references (empty cells are missing in the file)."""
    z = zipfile.ZipFile(path)
    shared = ["".join(t.text or "" for t in si.iter(_NS + "t")) for si in ET.fromstring(z.read("xl/sharedStrings.xml"))]
    names = [s.get("name") for s in ET.fromstring(z.read("xl/workbook.xml")).iter(_NS + "sheet")]
    out = {}
    for i, sheet in enumerate(names, 1):
        rows = []
        for r in ET.fromstring(z.read(f"xl/worksheets/sheet{i}.xml")).iter(_NS + "row"):
            cells = {}
            for c in r.iter(_NS + "c"):
                v = c.find(_NS + "v")
                text = "" if v is None else (shared[int(v.text)] if c.get("t") == "s" else v.text)
                cells[re.sub(r"\d", "", c.get("r"))] = text.strip()
            rows.append(cells)
        head = rows[0]
        out[sheet] = [{head[k]: v for k, v in r.items() if k in head} for r in rows[1:]]
    return out


# ------------------------------------------------------------------ MATLAB tables (MAT v5, table objects)
def _elements(b: bytes, i: int, end: int):
    while i + 8 <= end:
        t, n = struct.unpack_from("<II", b, i)
        if t >> 16:  # small element: type and size share the first word
            yield t & 0xFFFF, b[i + 4 : i + 4 + (t >> 16)]
            i += 8
            continue
        data = b[i + 8 : i + 8 + n]
        i += 8 + n + (0 if t == 15 else -n % 8)
        if t == 15:
            yield from _elements(raw := zlib.decompress(data), 0, len(raw))
        else:
            yield t, data


def _matrix(data: bytes):
    """Cell arrays as lists, strings as str, structs as dicts; everything else as None or raw bytes."""
    if not data:
        return None
    parts = list(_elements(data, 0, len(data)))
    cls = parts[0][1][0]
    if cls == 17:  # object: a class name around another matrix
        return [_matrix(d) for t, d in parts if t == 14]
    body = parts[3:]
    if cls == 1:
        return [_matrix(d) for t, d in body if t == 14]
    if cls == 2:
        width = struct.unpack("<i", body[0][1][:4])[0]
        names = [body[1][1][k : k + width].split(b"\0")[0].decode() for k in range(0, len(body[1][1]), width)]
        values = [_matrix(d) for t, d in body[2:] if t == 14]
        return dict(zip(names, values)) if len(names) == len(values) else values
    if cls == 4:
        t, d = body[0] if body else (16, b"")
        return d.decode({4: "utf-16-le", 17: "utf-16-le", 18: "utf-32-le"}.get(t, "utf-8"), "replace")
    return body[0][1] if cls == 9 and body else None


def read_mat_table(path: Path) -> list[dict[str, str]]:
    """Text columns of the one table stored in the file."""
    raw = path.read_bytes()
    blobs = [_matrix(d) for t, d in _elements(raw, 128, len(raw)) if t == 14]
    blob = max((b for b in blobs if isinstance(b, bytes)), key=len)  # MATLAB keeps objects in a hidden byte array
    found: list = []

    def walk(x) -> None:
        if isinstance(x, (list, dict)):
            found.append(x)
            for y in x.values() if isinstance(x, dict) else x:
                walk(y)

    for t, d in _elements(blob, 8, len(blob)):
        if t == 14:
            walk(_matrix(d))
    names = next(x for x in found if isinstance(x, list) and "vmhID" in x)
    data = next(x for x in found if isinstance(x, list) and len(x) == len(names) and x is not names
                and isinstance(x[names.index("vmhID")], list))
    n = len(data[names.index("vmhID")])
    cols = {k: v for k, v in zip(names, data) if isinstance(v, list) and len(v) == n}
    return [{k: (v[i] or "").strip() if isinstance(v[i], str) or v[i] is None else "" for k, v in cols.items()} for i in range(n)]


# ------------------------------------------------------------------ sets
def write(name: str, items: dict[str, dict], mets: dict, twins: dict[str, set[str]], extra: dict[str, dict] | None = None) -> None:
    rows = []
    for g in items.values():
        ids = {b for b in g["ids"] if b in mets}
        accepted = set().union(*(twins[b] for b in ids)) if ids else set()
        same = any(name_key(g["query"]) in (name_key(mets[b].name), name_key(mets[b].clean_name)) for b in ids)
        rows.append({"query": g["query"], "accepted_base_ids": "|".join(sorted(accepted)), "label_source": name,
                     "database_identifier": "|".join(sorted(g["raw"])), "label_status": "in_recon" if ids else "not_in_recon",
                     "n_studies": 1, "studies": "|".join(sorted(g["src"])), "recon_id_by_expert": "|".join(sorted(ids)),
                     "same_as_recon_name": int(same), **(extra or {}).get(g["query"], {})})
    rows.sort(key=lambda r: (r["label_status"], r["query"].lower()))
    with (EXT / f"expert_{name}.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    inr = [r for r in rows if r["label_status"] == "in_recon"]
    print(f"{name}: {len(rows)} names, {len(inr)} in Recon3D ({sum(1 - r['same_as_recon_name'] for r in inr)} written "
          f"differently from the Recon3D name), {len(rows) - len(inr)} not in Recon3D")


def main() -> None:
    mets = {m.base_id: m for m in load_recon3d(ROOT / "data" / "Recon3D.json")}
    by_plain = id_table(mets)
    by_mnx: dict[str, set[str]] = defaultdict(set)
    for b, m in mets.items():
        for x in m.annotations.get("metanetx.chemical", []):
            by_mnx[x].add(b)
    twins = {b: {b}.union(*(by_mnx[x] for x in m.annotations.get("metanetx.chemical", []))) for b, m in mets.items()}

    def ids_of(raw: str) -> set[str]:
        """Recon3D ids in one cell: a single id, or several ("CE4827;c226coa", "25dhb, HC00460")."""
        whole = by_plain.get(plain_id(raw)) if raw else None
        parts = {raw} if raw in mets else {whole} if whole else {by_plain.get(plain_id(p)) for p in re.split(r"[;|,]", raw) if p.strip()}
        return parts - {None}

    def add(items: dict, query: str, ids: set[str], raw: str, src: str) -> None:
        key = " ".join(query.lower().split())
        g = items.setdefault(key, {"query": query, "ids": set(), "raw": set(), "src": set()})
        g["ids"] |= ids
        g["raw"] |= {raw} - {""}
        g["src"].add(src)

    items: dict[str, dict] = {}
    for file in ("metapd_diagnosis.xlsx", "metapd_progression.xlsx"):
        for sheet, rows in read_xlsx(EXT / file).items():
            for r in rows if not sheet.endswith("_freq") else []:
                q, vmh = r.get("commonName") or r.get("name") or "", r.get("VMH") or ""
                if len(q) > 1:
                    add(items, q, ids_of(vmh) if not vmh.isdigit() else set(), vmh or f"pubchem:{r.get('PubchemID') or r.get('Pubchem') or ''}", sheet)
    write("metapd", items, mets, twins)

    items = {}
    for file, col in (("usda2026_info.mat", "name_usda"), ("frida2026_info.mat", "name_frida")):
        for r in read_mat_table(EXT / file):
            q, vmh = r.get(col, ""), r.get("vmhID", "")
            if q and vmh:  # nutrients without an id are mostly totals and minerals, so they say nothing
                add(items, q, ids_of(vmh), vmh, file[:4])
    write("nutrition", items, mets, twins)

    with (EXT / "humangem.yml").open(encoding="utf-8") as f:
        text = f.read()
    names = dict(re.findall(r"- !!omap\n\s+- id: (MAM\S+)\n\s+- name: (.+)\n", text[: text.index("- reactions:")]))
    items = {}
    with (EXT / "humangem_metabolites.tsv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            q = yaml.safe_load(names.get(r["mets"], '""'))
            if q and r["metRecon3DID"]:
                add(items, str(q), ids_of(r["metRecon3DID"]), r["metRecon3DID"], "humangem")
    write("humangem", items, mets, twins)

    earlier = set()
    for path in [ROOT / "data" / f"real_{s}.csv" for s in ("test", "holdout", "fresh")] + [EXT / f"expert_{s}.csv" for s in ("metapd", "nutrition", "humangem")]:
        with path.open(encoding="utf-8") as f:
            earlier |= {name_key(r["query"]) for r in csv.DictReader(f) if r["label_status"] == "in_recon"}
    items, extra = {}, {}
    for r in read_xlsx(EXT / "metabolon_crossmatch.xlsx")["Chemical Annotation"]:
        q, vmh = r["CHEMICAL_NAME"], r.get("VMH ID", "")
        if r["TYPE"] == "NAMED":  # the others are unidentified signals ("X-12345")
            add(items, q, ids_of(vmh.replace("/", ",")), vmh, "metabolon")
            extra[q] = {"label_check": CONTRADICTED.get(q, ""), "new_name": int(name_key(q) not in earlier),
                        "inchikey": r.get("INCHIKEY", ""), "formula": (r.get("INCHISTRING", "").split("/") + ["", ""])[1]}
    assert not (gone := set(CONTRADICTED) - set(extra)), gone
    write("metabolon", items, mets, twins, extra)


if __name__ == "__main__":
    main()
