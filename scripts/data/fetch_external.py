"""Download the expert-curated outside sources (test sets and synonym dictionaries) into data/external/.

  .venv/bin/python scripts/data/fetch_external.py            # everything that is missing (~730 MB)
  .venv/bin/python scripts/data/fetch_external.py --only metapd humangem

data/external/ is not tracked by git: COBRA.papers and COBRA.tutorials state no license, and MetaNetX passes on names
under the licenses of its own sources. data/external/SOURCES.tsv records URL, date, size and SHA-256.
"""

from __future__ import annotations

import argparse
import csv
import datetime
import hashlib
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "external"
_COBRA = "https://raw.githubusercontent.com/opencobra/COBRA.papers/master/"
_HGEM = "https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/main/model/"

# key -> [(file name, URL)]
SOURCES = {
    # test sets
    "metapd": [("metapd_diagnosis.xlsx", _COBRA + "2024_metaPD/input/DiagnosisSubset.xlsx"),
               ("metapd_progression.xlsx", _COBRA + "2024_metaPD/input/ProgressionSubset.xlsx")],
    "nutrition": [("usda2026_info.mat", _COBRA + "2025_nutritionToolbox/usdaDatabase/usda2026_infoFile.mat"),
                  ("frida2026_info.mat", _COBRA + "2025_nutritionToolbox/fridaDatabase/frida2026_infoFile.mat")],
    "humangem": [("humangem_metabolites.tsv", _HGEM + "metabolites.tsv"), ("humangem.yml", _HGEM + "Human-GEM.yml")],
    "metabolon": [("metabolon_crossmatch.xlsx", "https://raw.githubusercontent.com/opencobra/COBRA.tutorials/master/"
                   "dataIntegration/metaboAnnotator/data/metabolon_crossmatch_IT_withUpdatedInchiKey.xlsx")],
    # dictionaries
    "vmh": [("vmh_metabolites.tsv", _COBRA + "2020_WholeBodyModelling/Data/Recon3D_star/VMH_Metabolites.tsv")],
    "refmet": [("refmet.csv", "https://www.metabolomicsworkbench.org/databases/refmet/refmet_download.php")],
    "metanetx": [("mnx_chem_xref.tsv", "https://www.metanetx.org/ftp/latest/chem_xref.tsv")],
}


def fetch(name: str, url: str) -> list[str]:
    path, part = OUT / name, OUT / (name + ".part")
    sha, size = hashlib.sha256(), 0
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (research script)"})
    with urllib.request.urlopen(req, timeout=120) as r, part.open("wb") as f:
        while chunk := r.read(1 << 20):
            f.write(chunk)
            sha.update(chunk)
            size += len(chunk)
        expected = r.headers.get("Content-Length")
    if expected and int(expected) != size and not r.headers.get("Content-Encoding"):
        raise SystemExit(f"{name}: got {size} of {expected} bytes")
    part.replace(path)
    print(f"{name}: {size / 1e6:.1f} MB", flush=True)
    return [name, url, datetime.date.today().isoformat(), str(size), sha.hexdigest()]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="+", choices=list(SOURCES), default=list(SOURCES))
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    log = OUT / "SOURCES.tsv"
    rows = {}
    if log.exists():
        with log.open(encoding="utf-8") as f:
            rows = {r[0]: r for r in csv.reader(f, delimiter="\t")}
    for key in args.only:
        for name, url in SOURCES[key]:
            if (OUT / name).exists():
                print(f"{name}: already there")
                continue
            rows[name] = fetch(name, url)
            with log.open("w", encoding="utf-8", newline="") as f:
                csv.writer(f, delimiter="\t").writerows([["file", "url", "date", "bytes", "sha256"]]
                                                        + [r for n, r in rows.items() if n != "file"])


if __name__ == "__main__":
    main()
