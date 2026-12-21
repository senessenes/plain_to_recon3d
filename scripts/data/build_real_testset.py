"""Build a real-world test set from public MetaboLights studies (EBI).

Metabolite names are taken as the submitters wrote them in the studies' metabolite assignment
files (m_*_maf.tsv, read through the MetaboLights web service, column `metabolite_identification`). Ground truth comes from the identifier
the submitters gave (`database_identifier`, mostly ChEBI, sometimes HMDB), mapped to Recon3D
through Recon3D's own chebi / hmdb annotations. Only human studies are used.

Step 1 (network, resumable):   .venv/bin/python scripts/data/build_real_testset.py collect
Step 2 (offline):              .venv/bin/python scripts/data/build_real_testset.py label

Independent second set (other studies, unseen names):
  build_real_testset.py collect --tag holdout --seed 12 --exclude-studies data/real/scanned_studies.json
  build_real_testset.py label   --tag holdout --exclude-names data/real_test.csv

Outputs:
  data/real/metabolights_maf_rows.csv   raw (study, maf, name, database_identifier) rows
  data/real/scanned_studies.json        studies already scanned (resume support)
  data/real_test.csv                    labelled set: one row per unique (normalized) name
      columns: query, accepted_base_ids ("|"-separated), label_source, database_identifier,
               label_status (in_recon | id_not_in_recon), n_studies, studies

Labelling caveats (also printed):
  * Only names whose identifier maps to an annotated Recon3D metabolite get an in-Recon label,
    so the 1,116 Recon3D metabolites without any database link can never appear as targets.
  * id_not_in_recon rows have an identifier that no Recon3D metabolite carries. Most are truly
    outside Recon3D, but some may be Recon3D compounds whose annotation is missing; they are
    reported separately and not used as hard negatives.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import csv
import json
import random
import re
import sys
import time
import urllib.error
import urllib.request
from collections import defaultdict
from pathlib import Path

REAL_DIR = ROOT / "data" / "real"
RAW_CSV = REAL_DIR / "metabolights_maf_rows.csv"
SCANNED_JSON = REAL_DIR / "scanned_studies.json"
OUT_CSV = ROOT / "data" / "real_test.csv"

WS = "https://www.ebi.ac.uk/metabolights/ws"
USER_AGENT = "plain-to-recon-research/0.1"

MAX_STUDIES_SCANNED = 700
TARGET_HUMAN_STUDIES = 80
SEED = 11
EXCLUDED_STUDIES: set[str] = set()
EXCLUDED_NAMES_CSV: Path | None = None


def fetch(url: str, max_bytes: int | None = None, byte_range: str | None = None, tries: int = 6) -> bytes | None:
    """GET with retries/backoff (ftp.ebi.ac.uk refuses connections intermittently)."""
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            if byte_range:
                req.add_header("Range", f"bytes={byte_range}")
            with urllib.request.urlopen(req, timeout=60) as r:
                if max_bytes is not None:
                    data = r.read(max_bytes + 1)
                    return None if len(data) > max_bytes else data
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError):
            pass
        time.sleep(min(30.0, 1.5 * 2**attempt))
    return None


def fetch_json(path: str):
    data = fetch(f"{WS}/{path}")
    if not data:
        return None
    try:
        return json.loads(data)
    except json.JSONDecodeError:
        return None


def collect() -> None:
    """Uses the MetaboLights web service (ftp.ebi.ac.uk refuses connections from this network)."""
    REAL_DIR.mkdir(parents=True, exist_ok=True)
    scanned: dict[str, dict] = json.loads(SCANNED_JSON.read_text()) if SCANNED_JSON.exists() else {}
    listing = fetch_json("studies")
    if not listing:
        raise SystemExit("Could not fetch the MetaboLights study list")
    studies = listing["content"]
    rng = random.Random(SEED)
    print(f"seed {SEED}, {len(EXCLUDED_STUDIES)} studies excluded, writing {RAW_CSV.name}")
    rng.shuffle(studies)

    new_file = not RAW_CSV.exists() or RAW_CSV.stat().st_size == 0
    out = RAW_CSV.open("a", encoding="utf-8", newline="")
    w = csv.writer(out)
    if new_file:
        w.writerow(["study", "maf", "name", "database_identifier"])

    n_human = sum(1 for s in scanned.values() if s.get("human") and s.get("rows", 0) > 0)
    for sid in studies:
        if len(scanned) >= MAX_STUDIES_SCANNED or n_human >= TARGET_HUMAN_STUDIES:
            break
        if sid in scanned or sid in EXCLUDED_STUDIES:
            continue
        info: dict = {"human": False, "rows": 0}
        meta = fetch_json(f"studies/public/study/{sid}")
        if meta is None:
            info["error"] = "meta"
            scanned[sid] = info
            continue
        orgs = meta.get("content", {}).get("organism") or []
        info["human"] = any((o.get("organismName") or "").strip().lower() == "homo sapiens" for o in orgs)
        if info["human"]:
            files = fetch_json(f"studies/{sid}/files?include_raw_data=false") or {}
            mafs = [f["file"] for f in files.get("study", []) if f["file"].startswith("m_") and f["file"].endswith("maf.tsv")]
            for maf in mafs[:4]:
                tab = fetch_json(f"studies/{sid}/{maf}")
                if not tab:
                    continue
                for r in tab.get("data", {}).get("rows", []):
                    name = (r.get("metabolite_identification") or "").strip()
                    dbid = (r.get("database_identifier") or "").strip()
                    if name:
                        w.writerow([sid, maf, name, dbid])
                        info["rows"] += 1
            if info["rows"]:
                n_human += 1
        scanned[sid] = info
        out.flush()
        SCANNED_JSON.write_text(json.dumps(scanned))
        print(f"{sid:12s} human={info['human']!s:5s} rows={info['rows']:5d} | scanned {len(scanned)}, human with names {n_human}", flush=True)
        time.sleep(0.2)
    out.close()
    print(f"Done: scanned {len(scanned)} studies, {n_human} human studies with named metabolites -> {RAW_CSV}")


_CHEBI_RE = re.compile(r"CHEBI:\s*(\d+)", re.IGNORECASE)
_HMDB_RE = re.compile(r"HMDB0*(\d+)", re.IGNORECASE)
_JUNK_NAME_RE = re.compile(r"^(?:unknown|unk|unidentified|n/?a|-|\d+(?:\.\d+)?(?:_\d+(?:\.\d+)?)?)$", re.IGNORECASE)


def label() -> None:
    sys.path.insert(0, str(ROOT))
    from plain_to_recon.chem_normalizer import normalize_text
    from plain_to_recon.recon_loader import load_recon3d

    mets = load_recon3d(ROOT / "data" / "Recon3D.json")
    by_chebi: dict[str, set[str]] = defaultdict(set)
    by_hmdb: dict[str, set[str]] = defaultdict(set)
    for m in mets:
        for c in m.annotations.get("chebi", []):
            mm = _CHEBI_RE.search(c)
            if mm:
                by_chebi[mm.group(1)].add(m.base_id)
        for h in m.annotations.get("hmdb", []):
            mm = _HMDB_RE.search(h)
            if mm:
                by_hmdb[str(int(mm.group(1)))].add(m.base_id)

    excluded_names: set[str] = set()
    if EXCLUDED_NAMES_CSV is not None:
        with EXCLUDED_NAMES_CSV.open("r", encoding="utf-8") as f:
            excluded_names = {normalize_text(r["query"]) for r in csv.DictReader(f)}
    groups: dict[str, dict] = {}
    n_raw = n_noid = n_junk = n_seen = 0
    with RAW_CSV.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            n_raw += 1
            name = r["name"].strip()
            if len(name) < 2 or _JUNK_NAME_RE.match(name):
                n_junk += 1
                continue
            dbid = r["database_identifier"]
            ids: set[str] = set()
            src = ""
            known_id = False
            for c in _CHEBI_RE.findall(dbid):
                known_id = True
                ids |= by_chebi.get(c, set())
                src = "chebi"
            for h in _HMDB_RE.findall(dbid):
                known_id = True
                ids |= by_hmdb.get(str(int(h)), set())
                src = src or "hmdb"
            if not known_id:
                n_noid += 1
                continue
            key = normalize_text(name)
            if not key:
                continue
            if key in excluded_names:
                n_seen += 1
                continue
            g = groups.setdefault(
                key,
                {"query": name, "ids": set(), "src": set(), "dbid": set(), "studies": set(), "has_known_id": False},
            )
            g["ids"] |= ids
            g["src"].add(src)
            g["dbid"].add(dbid)
            g["studies"].add(r["study"])
            g["has_known_id"] = True

    rows_out = []
    conflicts = 0
    for key, g in groups.items():
        status = "in_recon" if g["ids"] else "id_not_in_recon"
        if len(g["dbid"]) > 1 and g["ids"]:
            conflicts += 1  # same name annotated with different IDs in different studies
        rows_out.append(
            {
                "query": g["query"],
                "accepted_base_ids": "|".join(sorted(g["ids"])),
                "label_source": "+".join(sorted(s for s in g["src"] if s)),
                "database_identifier": "|".join(sorted(g["dbid"]))[:200],
                "label_status": status,
                "n_studies": len(g["studies"]),
                "studies": "|".join(sorted(g["studies"]))[:200],
            }
        )
    rows_out.sort(key=lambda r: (r["label_status"], r["query"].lower()))
    with OUT_CSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()))
        w.writeheader()
        w.writerows(rows_out)

    n_in = sum(r["label_status"] == "in_recon" for r in rows_out)
    print(f"Raw MAF rows: {n_raw} | junk names: {n_junk} | rows without a ChEBI/HMDB id: {n_noid}")
    if EXCLUDED_NAMES_CSV is not None:
        print(f"Rows dropped because the (normalized) name is already in {EXCLUDED_NAMES_CSV.name}: {n_seen}")
    print(f"Unique names with an id: {len(rows_out)} -> in_recon {n_in}, id_not_in_recon {len(rows_out) - n_in}")
    print(f"Names labelled with several different ids across studies (kept, union of targets): {conflicts}")
    print(f"Saved -> {OUT_CSV}")


def main() -> None:
    import argparse

    global RAW_CSV, SCANNED_JSON, OUT_CSV, SEED, EXCLUDED_STUDIES, EXCLUDED_NAMES_CSV
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["collect", "label"])
    ap.add_argument("--tag", default="", help="Suffix for an independent set, e.g. 'holdout' -> data/real_holdout.csv")
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--exclude-studies", default=None, help="scanned_studies JSON whose studies must not be used")
    ap.add_argument("--exclude-names", default=None, help="labelled CSV whose names (normalized) must not appear")
    args = ap.parse_args()
    if args.tag:
        RAW_CSV = REAL_DIR / f"metabolights_maf_rows_{args.tag}.csv"
        SCANNED_JSON = REAL_DIR / f"scanned_studies_{args.tag}.json"
        OUT_CSV = ROOT / "data" / f"real_{args.tag}.csv"
    SEED = args.seed
    if args.exclude_studies:
        EXCLUDED_STUDIES = set(json.loads(Path(args.exclude_studies).read_text()))
    if args.exclude_names:
        EXCLUDED_NAMES_CSV = Path(args.exclude_names)
    collect() if args.cmd == "collect" else label()


if __name__ == "__main__":
    main()
