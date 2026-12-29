"""Corrected labels for the three MetaboLights sets: data/real_{test,holdout,fresh}_v2.csv.

  .venv/bin/python scripts/data/fix_real_labels.py

The labels were made by looking up the submitter's ChEBI / HMDB number among the numbers Recon3D lists for its
metabolites (build_real_testset.py, build_fresh_testset.py). Recon3D lists some numbers of other compounds, so
"HEPES" had an eicosanoid as its right answer. All links behind the 1,847 scored names were compared with MetaNetX;
those it did not confirm (248 names) were read one by one. Only links to clearly another compound or the opposite
isomer are changed; charge forms, salts, silylated derivatives and names that leave the isomer open are kept.
A second check compared the names themselves with their labels (names that ChEBI or Recon3D knows by dictionary, the
other 537 by reading): some submitters gave the number of another compound ("Ala-Ala" with tryptamine's).
The reading was done by Claude, not by an expert.

The first versions stay as they are. The rows and their order are the same; new column label_note says what changed.
"""

from __future__ import annotations

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from plain_to_recon.recon_loader import load_recon3d

# (Recon3D metabolite, number it wrongly lists) -> (what the number is, the right metabolite or "")
WRONG_LINKS = {
    ("creat", "CHEBI:16737"): ("creatinine", "crtn"),
    ("creat", "CHEBI:3910"): ("creatinine", "crtn"),
    ("creat", "HMDB562"): ("creatinine", "crtn"),
    ("3aib", "CHEBI:320"): ("D-3-aminoisobutyrate", "3aib__D"),
    ("3aib", "CHEBI:16320"): ("D-3-aminoisobutyrate", "3aib__D"),
    ("3aib", "HMDB2299"): ("D-3-aminoisobutyrate", "3aib__D"),
    ("CE2705", "CHEBI:43120"): ("6,7-dihydrobiopterin", "dhbpt"),
    ("CE2705", "HMDB2215"): ("4a-carbinolamine tetrahydrobiopterin", "thbpt4acam"),
    ("fru", "HMDB62538"): ("fructose 1-phosphate", "f1p"),
    ("fuc__L", "HMDB62489"): ("L-fucose 1-phosphate", "fuc1p__L"),
    ("CE7091", "CHEBI:42334"): ("HEPES", ""),
    ("CE2211", "CHEBI:11909"): ("epiallopregnanolone (3beta)", ""),
    ("4hphac", "CHEBI:31128"): ("4-acetoxyphenol", ""),
    ("4hphac", "HMDB60390"): ("4-acetoxyphenol", ""),
    ("pac", "CHEBI:8082"): ("phenyl acetate", ""),
    ("xu1p__D", "CHEBI:28566"): ("L-xylulose 1-phosphate", ""),
    ("lipoate", "HMDB14312"): ("(S)-lipoic acid", ""),
    ("lys__L", "HMDB3405"): ("D-lysine", ""),
    ("phllqne", "HMDB4198"): ("phylloquinol, the reduced form", ""),
    ("inost", "HMDB34220"): ("L-chiro-inositol", ""),
    ("limnen", "HMDB32473"): ("polylimonene", ""),
    ("CE1617", "HMDB12874"): ("9,13-di-cis-retinoate", ""),
    ("CE2872", "HMDB62348"): ("3,5-dimethoxybenzaldehyde", ""),
    ("ala__L", "HMDB62251"): ("a mannosyl chitobiosyl asparagine", ""),
    ("asp__L", "HMDB62186"): ("1-deoxy-1-(N6-lysino)-D-fructose", ""),
    ("asp__L", "HMDB62501"): ("N-acetyl-seryl-aspartate", "CE5868"),
    ("leu__L", "HMDB62203"): ("a triiodothyronine glucuronide", ""),
    ("minohp", "HMDB60271"): ("diphosphoinositol tetrakisphosphate", ""),
    ("CE5853", "HMDB62476"): ("GlcNAc3S-GlcA-Gal-Gal-Xyl", "hs_deg23"),  # name and formula agree
    ("CE5853", "HMDB62495"): ("IdoA-GlcNAc3S-GlcA-Gal-Gal-Xyl", "hs_deg22"),
    ("CE5853", "HMDB62475"): ("IdoA2S-GlcNAc3S-GlcA-Gal-Gal-Xyl", "hs_deg21"),
    **{("CE5853", f"HMDB{n}"): ("not alpha-CEHC glucuronide", "") for n in (62441, 62448)},
}
# The name and the submitter's number are plainly different compounds: name -> what the name is in Recon3D ("" = absent)
WRONG_NUMBER = {
    "4-(2-hydroxyethyl)piperazine-1-ethanesulfonic acid": "",
    "4-(2-Hydroxyethyl)-1-piperazine ethanesulfonic acid": "",
    "(2R)-2,3-Dihydroxypropanoic acid": "glyc__R",
    "9-HODE": "",
    "[ST hydrox] 3alpha-hydroxy-5alpha-androstan-17-one 3-sulfate": "CE6031",
    "alpha-lipoate": "lipoate",
    "Linoelaidic acid": "lneldc",
    "N-Acetyl-D-Glucosamine 6-Phosphate": "acgam6p",
    "Oxaceprol": "",
    "Pro-Trp": "",
    "Pyridine-3,4-dicarboxylic acid": "",
    "4-piperidinecarboxamide": "",
    "5,6-Dihydroxyprostaglandin F1a": "",
    "6-Hydroxysandoricin": "",
    "Ala-Ala": "",  # Recon3D has D-alanyl-D-alanine only
    "Alpha-Amino isobutyric acid": "",
    "D-chiro-Inositol": "",
    "D-Homocysteine": "",
    "D-Tyrosine": "",
    "Dipivefrin": "",
    "DL-Glutamine": "gln__L",
    "DL-β-Leucine": "",
    "His-Lys": "",
    "His-ser": "",
    "Homoharringtonine": "",
    "Ile-Pro": "",
    "Inosine 2',3'-cyclic phosphate": "",
    "L(-)-Glutathione": "gthrd",
    "Leu-Gly": "leugly",
    "Myo-Inositol, 1,3,4,5,6-pentakis-O-(trimethylsilyl)-, bis(trimethylsilyl) phosphate": "",  # the 2-phosphate
    "Phosphoric acid, 2-(trimethylsiloxy)-1-[(trimethylsiloxy)methyl]ethyl bis(trimethylsilyl) ester": "glyc2p",
    "TAURODEHYDROCHOLATE": "",
    "thiopentane": "",
    "trans-brassidic acid": "",
    "Zymosterol intermediate 2": "zym_int2|M01067",
    "18-CoA-18-oxo-dinor-LTB4": "",
    "Malonyl-Carnitin": "HC10859|c3dc",
    "Protein serine": "Ser_Gly_Ala_X_Gly",
}
# The number is junk but the label it gave is right (racemic names keep the L form, as elsewhere in the sets)
KEEP = {"DL-Alanine"}
_ID_RE = re.compile(r"CHEBI:\s*(\d+)|HMDB:?0*(\d+)", re.I)


def ids_in(cell: str) -> set[str]:
    return {f"CHEBI:{c}" if c else f"HMDB{h}" for c, h in _ID_RE.findall(cell)}


def main() -> None:
    mets = load_recon3d(ROOT / "data" / "Recon3D.json")
    links: dict[str, set[str]] = defaultdict(set)
    for m in mets:
        for db in ("chebi", "hmdb"):
            for x in m.annotations.get(db, []):
                for i in ids_in(x if ":" in x or db == "hmdb" else f"CHEBI:{x}"):
                    links[m.base_id].add(i)
    assert not (gone := [k for k in WRONG_LINKS if k[1] not in links[k[0]]]), gone
    assert not (bad := {r for v in (*WRONG_NUMBER.values(), *(r for _, r in WRONG_LINKS.values())) for r in v.split("|") if r} - {m.base_id for m in mets}), bad

    names = set()
    for part in ("test", "holdout", "fresh"):
        with (ROOT / "data" / f"real_{part}.csv").open(encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        moved = dropped = 0
        for r in rows:
            r["label_note"] = ""
            if r["label_status"] != "in_recon":
                continue
            old, new, notes = r["accepted_base_ids"].split("|"), set(), []
            if r["query"] in WRONG_NUMBER:
                names.add(r["query"])
                new = set(WRONG_NUMBER[r["query"]].split("|")) - {""}
                notes = [f"not {'|'.join(old)}: name and number are different compounds"]
            elif r["query"] not in KEEP:
                ids = ids_in(r["database_identifier"])
                for b in old:
                    wrong = [i for i in sorted(ids & links[b]) if (b, i) in WRONG_LINKS]
                    if wrong and not (ids & links[b]) - set(wrong):
                        what, right = WRONG_LINKS[(b, wrong[0])]
                        new |= {right} - {""}
                        notes.append(f"not {b}: {wrong[0]} is {what}")
                    else:
                        new.add(b)
            if notes:
                r.update(accepted_base_ids="|".join(sorted(new)), label_status="in_recon" if new else "id_not_in_recon",
                         label_note="; ".join(notes))
                moved += bool(new)
                dropped += not new
                if not re.search(r"[;|]", r["query"]):
                    print(f"  {part:8s}{r['query'][:60]:62s}{r['accepted_base_ids'] or '-':10s}{r['label_note']}")
        with (ROOT / "data" / f"real_{part}_v2.csv").open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"real_{part}_v2.csv: {len(rows)} rows, {moved} with another answer, {dropped} without an answer")
    assert names == set(WRONG_NUMBER), set(WRONG_NUMBER) - names


if __name__ == "__main__":
    main()
