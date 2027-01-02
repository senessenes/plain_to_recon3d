"""Metabolitics and this project on the tumour sets of the pan-cancer metabolomics archive (pancancer_metabolomics v0.3.4).

  .venv/bin/python scripts/eval/compare_pancancer.py names ~/Downloads/pancancer_metabolomics_v.0.3.4.tar.gz
  .venv/bin/python scripts/eval/compare_pancancer.py run       # both methods; asks RefMet for names not in its cache
  .venv/bin/python scripts/eval/compare_pancancer.py report    # labels and numbers, results/pancancer_*.{csv,json}

Right answers come from the numbers the measuring laboratory gave, not from the name:
  * Metabolon sets: KEGG and HMDB numbers and Metabolon's own compound number (COMP_ID) in the original file.
  * OV, LiverCancer: the file has names only, but Metabolon measured them too; a name written exactly as in the
    other Metabolon files gets the numbers it has there. Other names have no label.
  * COAD: KEGG and HMDB numbers of the file's own information sheet.
Left out: GBM (numbers were looked up from the names), the flow-sorted ovarian data (numbers, no names).
ccRCC3 has the names of ccRCC2, ICC and HCC are one file (LiverCancer): each list counts once.

A number leads to Recon3D ids through Recon3D's own annotations, VMH, MetaNetX (HMDB only) and, by COMP_ID, the
Metabolon table of the group behind Recon3D. All ids found are accepted; FIXES holds the corrections made by reading.

The report counts every named metabolite. An answer to a name without a label is looked up in
data/pancancer_read_answers.csv: both methods' answers read one by one with the same rule (by Claude, not an expert).
right = the same compound; class = only a class record ("Sphingomyelin"), counted as wrong; wrong = anything else.

data/pancancer_not_in_recon3d.csv lists names without a metabolite of their own in Recon3D and why. Only the first reason
counts for "without_absent" (the result without these names):
  no metabolite with this formula   no Recon3D metabolite has the compound's formula (from the structure in the Metabolon table
                                    or RefMet), one hydrogen more or less allowed
  read: ...                         judged by reading (by Claude, not an expert); kept for information, these names stay in the test
One name fits the first reason and is not listed, as Recon3D has a record of it with another formula:
1-docosahexaenoylglycerophosphoethanolamine. class_record_only = Recon3D has a record for the whole lipid class.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import argparse
import csv
import io
import json
import re
import tarfile
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from multiprocessing import Pool

from plain_to_recon.recon_loader import load_recon3d
from plain_to_recon.review_policy import NOT_EXACT
from scripts.data.build_expert_testsets import EXT, id_table, plain_id, read_xlsx
from scripts.data.fix_real_labels import WRONG_LINKS

# set -> sheet of the original file that holds names and numbers
SHEETS = {"BRCA1": "metinfo", "BRCA2": "OrigScale", "ccRCC1": "OrigScale", "ccRCC2": "OrigScale", "ccRCC4": "OrigScale",
          "COAD": "metinfo", "DLBCL": "metanno", "HurthleCC": "OrigScale (Tissue)", "LiverCancer": "data_HCC",
          "OV": "metinfo", "PDAC": "OrigScale", "PRAD": "metinfo"}
NAMES_ONLY = ("LiverCancer", "OV")
READ = ROOT / "data" / "pancancer_read_answers.csv"
ABSENT = ROOT / "data" / "pancancer_not_in_recon3d.csv"
NAMES, ANSWERS = EXT / "pancancer_names.csv", EXT / "pancancer_answers.csv"
_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
_REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"


def _xml(data: bytes) -> ET.Element:
    """Files saved as "strict" OOXML use other namespace names."""
    for strict, usual in ((b"http://purl.oclc.org/ooxml/spreadsheetml/main", _NS), (b"http://purl.oclc.org/ooxml/officeDocument/relationships", _REL[:-2])):
        data = data.replace(strict, usual.strip("{}").encode())
    return ET.fromstring(data)


def read_sheet(data: bytes, sheet: str) -> list[list[str]]:
    z = zipfile.ZipFile(io.BytesIO(data))
    shared = ["".join(t.text or "" for t in si.iter(_NS + "t")) for si in _xml(z.read("xl/sharedStrings.xml"))]
    target = {r.get("Id"): r.get("Target") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
    part = next(target[s.get(_REL)] for s in _xml(z.read("xl/workbook.xml")).iter(_NS + "sheet") if s.get("name") == sheet)
    rows = []
    for row in _xml(z.read(part.lstrip("/") if part.startswith("/xl") else f"xl/{part}")).iter(_NS + "row"):
        cells: dict[int, str] = {}
        for c in row:
            col = 0
            for ch in re.match("[A-Z]+", c.get("r"))[0]:
                col = col * 26 + ord(ch) - 64
            v = c.find(_NS + "v")
            text = "".join(t.text or "" for t in c.iter(_NS + "t")) if c.get("t") == "inlineStr" else "" if v is None else v.text or ""
            cells[col - 1] = (shared[int(text)] if c.get("t") == "s" and text else text).strip()
        rows.append([cells.get(i, "") for i in range(max(cells, default=-1) + 1)])
    return rows


def hmdb(s: str) -> set[str]:
    return {str(int(x)) for x in re.findall(r"HMDB0*(\d+)", s or "", re.I)}


def kegg(s: str) -> set[str]:
    return set(re.findall(r"\bC\d{5}\b", s or ""))


def rows_of(job: tuple[str, bytes]) -> list[list[str]]:
    """[set, name, comp_id, kegg, hmdb] per metabolite of one file."""
    name, data = job
    rows = read_sheet(data, SHEETS[name])
    if name == "LiverCancer":
        return [[name, n, "", "", ""] for n in rows[0][1:] if n]
    if name == "OV":
        return [[name, r[0], "", "", ""] for r in rows[1:] if r and r[0]]
    at = next(i for i, r in enumerate(rows) if any(c.upper().startswith("BIOCHEMICAL") for c in r) and any("KEGG" in c.upper() for c in r))
    head, body = rows[at][:40], [r[:40] + [""] * (40 - len(r)) for r in rows[at + 1:]]
    q = next(i for i, c in enumerate(head) if c.upper().startswith("BIOCHEMICAL"))
    comp = next((i for i, c in enumerate(head) if re.fullmatch(r"COMP[_ ]ID(str)?", c, re.I)), None)
    out = []
    for r in body:  # the HMDB column has no proper header in most files: its cells are recognised
        if r[q]:
            text = " ".join(c for i, c in enumerate(r) if i != q)
            out.append([name, r[q], re.sub(r"\D", "", r[comp]) if comp is not None else "", " ".join(sorted(kegg(text))),
                        " ".join(f"HMDB{h}" for h in sorted(hmdb(text), key=int))])
    return out


def names(archive: Path) -> None:
    jobs = []
    with tarfile.open(archive) as tar:
        for m in tar:
            p = Path(m.name)
            if p.parent.name == "metabolomics_original" and p.stem in SHEETS:
                jobs.append((p.stem, tar.extractfile(m).read()))
    with Pool(4) as pool:
        found = [r for rows in pool.map(rows_of, sorted(jobs), chunksize=1) for r in rows]
    known: dict[str, list[str]] = {}
    for r in found:
        if r[0] not in (*NAMES_ONLY, "COAD"):
            old = known.setdefault(r[1].lower(), ["", "", ""])
            known[r[1].lower()] = [old[0] or r[2], *(" ".join(sorted(set(o.split()) | set(x.split()))) for o, x in zip(old[1:], r[3:]))]
    with NAMES.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["set", "query", "comp_id", "kegg", "hmdb"])
        for r in found:
            w.writerow([*r[:2], *known.get(r[1].lower(), ["", "", ""])] if r[0] in NAMES_ONLY else r)
    for s in SHEETS:
        rows = [r for r in found if r[0] == s]
        print(f"{s:12s} {len(rows)} names, {sum(r[1].lower() in known for r in rows)} in a Metabolon file")


def read(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def is_unknown(name: str) -> bool:
    return bool(re.match(r"X ?- ?\d|Unknown", name))


def run() -> None:
    from reconcile import Reconciler
    from scripts.eval.compare_metabolitics import base, metabolitics

    todo = sorted({r["query"] for r in read(NAMES) if not is_unknown(r["query"])})
    theirs = metabolitics(todo)
    ours = Reconciler(curation=False, recon="bigg").match(todo)
    with ANSWERS.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["query", "metabolitics", "step", "ours", "p", "reasons"])
        for q, (t, step), o in zip(todo, theirs, ours):
            entry = o.base_id if o.base_id and o.status not in NOT_EXACT else ""
            w.writerow([q, base(t) or "", step, entry, f"{o.probability:.4f}", "; ".join(o.review_reasons)])
    print(len(todo), "different names")


def id_sources() -> dict[str, dict[str, set[str]]]:
    """{source: {number: Recon3D ids}}; numbers are HMDB digits, KEGG ids or Metabolon compound numbers."""
    mets = load_recon3d(ROOT / "data" / "Recon3D.json")
    ids = {m.base_id for m in mets}
    table = id_table(ids)
    src: dict[str, dict[str, set[str]]] = {s: defaultdict(set) for s in ("recon3d", "vmh", "metanetx", "thiele")}
    wrong = {(b, i.removeprefix("HMDB")) for b, i in WRONG_LINKS if i.startswith("HMDB")}
    for m in mets:
        for x in {h for a in m.annotations.get("hmdb", []) for h in hmdb(a)} | set(m.annotations.get("kegg.compound", [])):
            if (m.base_id, x) not in wrong:
                src["recon3d"][x].add(m.base_id)
    with (EXT / "vmh_metabolites.tsv").open(encoding="utf-8", errors="replace", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            if b := table.get(plain_id(r["abbreviation"])):
                for x in hmdb(r["hmdb"]) | kegg(r["keggId"]):
                    if (b, x) not in wrong:
                        src["vmh"][x].add(b)
    of_mnx, by_mnx = defaultdict(set), defaultdict(set)
    with (EXT / "mnx_chem_xref.tsv").open(encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("hmdb:HMDB"):
                x, mnx = ln.split("\t")[:2]
                of_mnx[next(iter(hmdb(x)))].add(mnx)
            elif ln.startswith("bigg.metabolite:"):
                x, mnx = ln.split("\t")[:2]
                if (b := x.split(":", 1)[1]) in ids:
                    by_mnx[mnx].add(b)
    for x, ms in of_mnx.items():
        if bs := {b for m in ms for b in by_mnx.get(m, ())}:
            src["metanetx"][x] |= bs
    for r in read_xlsx(EXT / "metabolon_crossmatch.xlsx")["Chemical Annotation"]:
        for v in re.split(r"[,/;| ]+", r.get("VMH ID", "")):
            if b := table.get(plain_id(v)):
                src["thiele"]["M" + r["COMP_ID"]].add(b)
    return src


# Ids of whole classes ("1-Acylglycerol-VLDL-Pool"), no answer for a single compound
POOLS = {"HC02076", "M00503", "M00510"}
# Every label was read next to its name, those both methods agreed with as well (by Claude, not an expert). Changed
# are only labels that name another compound, or one isomer / one of two equal records where the name leaves it open.
# name in small letters -> (accepted ids, "" = Recon3D has no such metabolite; why). Same labels for both methods.
_ISOMER, _TWICE, _ABSENT = "the name leaves the isomer open", "Recon3D has this compound twice", "Recon3D does not have it; "
FIXES: dict[str, tuple[str, str]] = {
    "1,2-propanediol": ("12ppd__R|12ppd__S", _ISOMER),
    "3-aminoisobutyrate": ("3aib|3aib__D", _ISOMER),
    "arabitol": ("abt|abt__D", _ISOMER + "; rbt is ribitol"),
    "arabitol/xylitol": ("abt|abt__D|xylt", _ISOMER),
    "dihomo-linoleate (20:2n6)": ("M00008|eidi1114ac", _TWICE),
    "laurylcarnitine": ("M01729|ddeccrn", _TWICE),
    "laurylcarnitine (c12)": ("M01729|ddeccrn", _TWICE + "; 2oxoadp comes from a wrong number"),
    "oleoylcarnitine": ("octdececrn|odecrn", _TWICE),
    "1-stearoylglycerol (1-monostearin)": ("magste_hs", "the KEGG number is a whole class"),
    "1-margaroylglycerophosphocholine (17:0)": ("pcholhep_hs", "the others have other chains"),
    "4-acetaminophen sulfate": ("sulpacmp", "acmp is acetaminophen itself"),
    "docosapentaenoate (n6 dpa; 22:5n6)": ("dcsptn1", "clpnd is the n3 isomer, crvnc is DHA"),
    "docosapentaenoate (n3 dpa; 22:5n3)": ("clpnd", "dcsptn1 is the n6 isomer"),
    "docosapentaenoate (dpa; 22:5n3)": ("clpnd", "dcsptn1 is the n6 isomer"),
    "gulonate*": ("guln__L", "glcn is gluconate"),
    "n-acetylmannosamine": ("acmana", "acgam is N-acetylglucosamine"),
    "nad+": ("nad", "the laboratory's file has the number of NADP+ here"),
    "palmitoylcarnitine": ("pmtcrn", "hdcecrn is C16:1"),
    "palmitoylcarnitine (c16)": ("pmtcrn", "hdcecrn is C16:1"),
    "palmitoyl ethanolamide": ("pmeth", "hexdeceeth is C16:1"),
    "ribitol": ("rbt", "the others are its isomers"),
    "xylitol": ("xylt", "abt__D is arabitol"),
    "1-methylhistidine": ("", _ABSENT + "3mhis is 3-methylhistidine"),
    "2-methylbutyrylcarnitine (c5)": ("", _ABSENT + "ivcrn is isovalerylcarnitine"),
    "2-palmitoleoyl-gpc (16:1)*": ("", _ABSENT + "pcholpalme_hs is the 1-acyl isomer"),
    "2-palmitoleoyl-gpc* (16:1)*": ("", _ABSENT + "pcholpalme_hs is the 1-acyl isomer"),
    "7-beta-hydroxycholesterol": ("", _ABSENT + "xol7a is the alpha isomer"),
    "ala-ala": ("", _ABSENT + "alaala is D-alanyl-D-alanine"),
    "alanylalanine": ("", _ABSENT + "alaala is D-alanyl-D-alanine"),
    "allo-threonine": ("", _ABSENT + "thr__L is threonine"),
    "andro steroid monosulfate 1*": ("", _ABSENT + "the structure is C19H28O6S, CE6031 is C19H30O5S"),
    "chiro-inositol": ("", _ABSENT + "inost is myo-inositol"),
    "epiandrosterone sulfate": ("", _ABSENT + "dheas and CE6031 are other steroids"),
    "erythronate*": ("", _ABSENT + "thrnt is threonate"),
    "inositol 2-phosphate (i2p)": ("", _ABSENT + "the labels are the 1-, 3- and 4-phosphate"),
    "n-delta-acetylornithine": ("", _ABSENT + "acorn is N2-acetylornithine"),
    "n-delta-acetylornithine*": ("", _ABSENT + "acorn is N2-acetylornithine"),
    "o-cresol sulfate": ("", _ABSENT + "pcs is p-cresol sulfate"),
    "orotidine": ("", _ABSENT + "orot5p is its phosphate"),
    "pregn steroid monosulfate*": ("", _ABSENT + "the structure is pregnenediol sulfate"),
    "pregnenediol sulfate (c21h34o5s)*": ("", _ABSENT + "prgnlones is pregnenolone sulfate"),
    "sphingomyelin (d18:0/18:0, d19:0/17:0)*": ("", _ABSENT + "sphmyln18118_hs is d18:1/18:0"),
}


def labelled() -> list[dict]:
    """The names with an answer in Recon3D; `accepted0` before FIXES, `by` = {source: ids}."""
    src, out = id_sources(), []
    answers = {r["query"]: r for r in read(ANSWERS)}
    for r in read(NAMES):
        if is_unknown(r["query"]):
            continue
        numbers = [h.removeprefix("HMDB") for h in r["hmdb"].split()] + r["kegg"].split() + ["M" + r["comp_id"]]
        by = {s: set().union(*(t.get(x, set()) for x in numbers)) for s, t in src.items()}
        r["by"] = {s: sorted(b) for s, b in by.items() if b}
        r["accepted0"] = sorted(set().union(*by.values()))
        r["accepted"], r["note"] = [b for b in r["accepted0"] if b not in POOLS], ""
        if r["accepted0"] and (fix := FIXES.get(r["query"].lower())):
            r["accepted"], r["note"] = [b for b in fix[0].split("|") if b], fix[1]
        out.append({**answers[r["query"]], **r})
    return out


def counts(rows: list[dict], who: str, key: str = "accepted") -> dict:
    rows = [r for r in rows if r[key]]
    given = [r for r in rows if r[who]]
    return {"n": len(rows), "given": len(given), "right": sum(r[who] in r[key] for r in given)}


def judge(rows: list[dict]) -> None:
    """verdict_<method> and by_<method> for every answer: from the label, the same name's label in another set, or READ."""
    read_by = {(r["name"], r["answer"]): r["verdict"] for r in read(READ)}
    of_name: dict[str, set[str]] = defaultdict(set)
    first: dict[str, str] = {}
    for r in rows:
        of_name[r["query"].lower()] |= set(r["accepted"])
        first.setdefault(r["query"].lower(), r["query"])
    for r in rows:
        ids = r["accepted"] or of_name[r["query"].lower()]
        for who in ("metabolitics", "ours"):
            a, by = r[who], ""
            verdict = ""
            if a and ids:
                verdict, by = "right" if a in ids else "wrong", "label" if r["accepted"] else "label in another set"
            elif a:
                verdict, by = read_by[first[r["query"].lower()], a], "read"
            r["verdict_" + who], r["by_" + who] = verdict, by


def once_each(rows: list[dict]) -> list[dict]:
    """One row per name (upper and lower case alike). Any id that the label of one of the sets accepts is accepted."""
    of_name: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        of_name[r["query"].lower()].append(r)
    out = []
    for same in of_name.values():
        best = dict(max(same, key=lambda r: bool(r["accepted"])))
        for key in ("accepted", "accepted0"):
            best[key] = sorted({b for r in same for b in r[key]})
        for who in ("metabolitics", "ours"):
            assert len({r[who] for r in same}) == 1, best["query"]
            if any(r["verdict_" + who] == "right" for r in same):
                best["verdict_" + who] = "right"
        out.append(best)
    return out


def report() -> None:
    rows = labelled()
    known = {m.base_id for m in load_recon3d(ROOT / "data" / "Recon3D.json")}
    assert not (bad := {b for ids, _ in FIXES.values() for b in ids.split("|") if b} - known), bad
    assert not (bad := set(FIXES) - {r["query"].lower() for r in rows if r["accepted0"]}), bad
    judge(rows)
    sets = {s: [r for r in rows if r["set"] == s] for s in SHEETS}
    sets["TOTAL"] = rows
    sets["UNIQUE"] = once_each(rows)
    absent = {r["name"].lower(): r["class_record_only"] for r in read(ABSENT) if r["why"] == "no metabolite with this formula"}
    assert not (bad := {r["query"] for r in rows if r["query"].lower() in absent and "right" in (r["verdict_ours"], r["verdict_metabolitics"])}), bad
    assert not (bad := {r["query"] for r in rows if r["query"].lower() in absent and r["accepted"]}), bad

    def score(part: list[dict], who: str) -> dict:
        v = [r["verdict_" + who] for r in part if r[who]]
        return {"names": len(part), "given": len(v), "right": v.count("right"), "class_only": v.count("class"),
                "judged_by_reading": sum(r["by_" + who] == "read" for r in part)}

    result = []
    for s, sub in sets.items():
        present = [r for r in sub if r["query"].lower() not in absent]
        with_classes = [r for r in sub if absent.get(r["query"].lower(), "yes")]
        for who in ("metabolitics", "ours"):
            c, few = score(sub, who), score(present, who)
            result.append({"set": s, "method": who, **c, "without_absent": few, "without_absent_keeping_classes": score(with_classes, who),
                           "labelled_only": counts(sub, who), "labelled_before_fixes": counts(sub, who, "accepted0")})
            k = result[-1]["labelled_only"]
            print(f"{s:12s} {who:13s} {c['names']:5d} names  matched {100 * c['given'] / c['names']:5.1f}%  right {100 * c['right'] / c['given']:5.1f}%  "
                  f"wrong {c['given'] - c['right']:4d} (class only {c['class_only']:3d}), read {c['judged_by_reading']:4d} | without absent: {few['names']} names "
                  f"{100 * few['given'] / few['names']:5.1f}% {100 * few['right'] / few['given']:5.1f}% | labelled names only: "
                  f"{100 * k['given'] / k['n']:5.1f}% {100 * k['right'] / k['given']:5.1f}% of {k['n']}")
    (ROOT / "results" / "pancancer_comparison.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
    with (ROOT / "results" / "pancancer_names.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["set", "name", "accepted", "label_from", "label_note", "metabolitics", "metabolitics_verdict", "metabolitics_judged_by",
                    "ours", "ours_verdict", "ours_judged_by", "ours_warning", "not_in_recon3d"])
        for r in rows:
            w.writerow([r["set"], r["query"], "|".join(r["accepted"]), "|".join(r["by"]), r["note"], r["metabolitics"], r["verdict_metabolitics"],
                        r["by_metabolitics"], r["ours"], r["verdict_ours"], r["by_ours"], r["reasons"],
                        "yes" if r["query"].lower() in absent else ""])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("names").add_argument("archive", type=Path)
    sub.add_parser("run")
    sub.add_parser("report")
    a = ap.parse_args()
    names(a.archive) if a.cmd == "names" else run() if a.cmd == "run" else report()
