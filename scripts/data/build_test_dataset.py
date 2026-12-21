"""Build an independent 1,000-metabolite benchmark dataset with Recon3D ground truth.

Combines:
  1. Real external synonyms from KEGG (kegg_compounds.tsv) for Recon3D metabolites
     that have KEGG cross-references (preferring names that differ from Recon3D's name).
  2. Realistic metabolomics-style perturbations on unannotated (NO-DB) Recon3D metabolites
     (typos, formatting/Greek/bracket shifts, salt/acid forms, stereochemistry drops, etc.).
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
from pathlib import Path

from plain_to_recon.recon_loader import ReconMetabolite, load_recon3d

DATA_DIR = ROOT / "data"
RECON_PATH = DATA_DIR / "Recon3D.json"
KEGG_PATH = DATA_DIR / "kegg_compounds.tsv"
OUT_CSV = DATA_DIR / "test_1000.csv"


def load_kegg_names(path: Path) -> dict[str, list[str]]:
    """Parse KEGG list/compound TSV -> {C00001: ['H2O', 'Water'], ...}."""
    mapping: dict[str, list[str]] = {}
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or "\t" not in line:
                continue
            cid, names_str = line.split("\t", 1)
            cid = cid.replace("cpd:", "").strip()
            names = [n.strip() for n in names_str.split(";") if n.strip()]
            if names:
                mapping[cid] = names
    return mapping


def _inject_typo(s: str, rng: random.Random) -> str:
    """Introduce a single realistic human typo (adjacent swap or missing char) in a long word."""
    words = s.split()
    long_idxs = [i for i, w in enumerate(words) if len(w) >= 6 and w.isalpha()]
    if not long_idxs:
        return s
    idx = rng.choice(long_idxs)
    w = words[idx]
    pos = rng.randint(1, len(w) - 2)
    op = rng.choice(["swap", "drop", "double"])
    if op == "swap":
        w = w[:pos] + w[pos + 1] + w[pos] + w[pos + 2 :]
    elif op == "drop":
        w = w[:pos] + w[pos + 1 :]
    else:
        w = w[:pos] + w[pos] + w[pos:]
    words[idx] = w
    return " ".join(words)


def _perturb_nodb_name(raw_name: str, rng: random.Random) -> tuple[str, str]:
    """Apply realistic independent metabolomics-style transformations to a Recon3D name."""
    s = raw_name.strip()
    ops_applied: list[str] = []

    # Randomly apply 1 to 3 realistic transformations
    transforms = [
        "greek",
        "coa_style",
        "acid_salt",
        "drop_stereo",
        "punct_shift",
        "typo",
        "case_noise",
    ]
    rng.shuffle(transforms)

    for t in transforms:
        if len(ops_applied) >= 2 and rng.random() < 0.55:
            break

        if t == "greek":
            new_s = re.sub(r"\balpha\b", "α", s, flags=re.IGNORECASE)
            new_s = re.sub(r"\bbeta\b", "β", new_s, flags=re.IGNORECASE)
            new_s = re.sub(r"\bgamma\b", "γ", new_s, flags=re.IGNORECASE)
            new_s = re.sub(r"\bdelta\b", "Δ", new_s, flags=re.IGNORECASE)
            if new_s != s:
                s = new_s
                ops_applied.append("greek")

        elif t == "coa_style":
            if re.search(r"coenzyme\s+a", s, re.IGNORECASE):
                repl = rng.choice(["CoA", "CoA-SH", "coenzyme-A"])
                s = re.sub(r"coenzyme\s+a", repl, s, flags=re.IGNORECASE)
                ops_applied.append("coa_style")
            elif re.search(r"\bcoa\b", s, re.IGNORECASE):
                repl = rng.choice(["Coenzyme A", "CoA-SH"])
                s = re.sub(r"\bcoa\b", repl, s, flags=re.IGNORECASE)
                ops_applied.append("coa_style")

        elif t == "acid_salt":
            if re.search(r"ate$", s, re.IGNORECASE) and not re.search(r"(?:phosphate|sulfate)$", s, re.IGNORECASE):
                if rng.random() < 0.7:
                    s = re.sub(r"ate$", "ic acid", s, flags=re.IGNORECASE)
                    ops_applied.append("ate_to_acid")
                else:
                    s = rng.choice(["Sodium ", "Potassium "]) + s.lower()
                    ops_applied.append("salt")
            elif re.search(r"ic\s+acid$", s, re.IGNORECASE):
                s = re.sub(r"ic\s+acid$", "ate", s, flags=re.IGNORECASE)
                ops_applied.append("acid_to_ate")

        elif t == "drop_stereo":
            new_s = re.sub(
                r"\b(?:cis|trans|all-trans|all-cis|d|l|dl|2e|2z|3s|3r|2s|2r)\b[-,\s]*",
                "",
                s,
                count=1,
                flags=re.IGNORECASE,
            ).strip(" ,-")
            if new_s != s and len(new_s) >= 5:
                s = new_s
                ops_applied.append("drop_stereo")

        elif t == "punct_shift":
            if "-" in s:
                s = s.replace("-", rng.choice([" ", ""]))
                ops_applied.append("dehyphen")
            elif " " in s:
                s = re.sub(r"\s+", "-", s, count=1)
                ops_applied.append("hyphenate")

        elif t == "typo":
            if rng.random() < 0.45:
                new_s = _inject_typo(s, rng)
                if new_s != s:
                    s = new_s
                    ops_applied.append("typo")

        elif t == "case_noise":
            if rng.random() < 0.4:
                s = s.lower() if rng.random() < 0.7 else s.upper()
                ops_applied.append("case")

    if not ops_applied:
        s = _inject_typo(s, rng)
        ops_applied.append("typo")

    return s.strip(), "+".join(ops_applied)


def build_dataset(target_size: int = 1000, seed: int = 42) -> list[dict[str, str]]:
    rng = random.Random(seed)
    mets = load_recon3d(RECON_PATH)
    kegg = load_kegg_names(KEGG_PATH)

    rows: list[dict[str, str]] = []
    used_base_ids: set[str] = set()

    # 1. Real external KEGG synonyms (~600 entries)
    kegg_candidates: list[tuple[ReconMetabolite, list[str]]] = []
    for m in mets:
        kegg_ids = m.annotations.get("kegg.compound", [])
        ext_names: list[str] = []
        for kid in kegg_ids:
            ext_names.extend(kegg.get(kid, []))
        if ext_names:
            kegg_candidates.append((m, ext_names))

    rng.shuffle(kegg_candidates)
    for m, ext_names in kegg_candidates:
        if len(rows) >= 600:
            break
        # Prefer KEGG names that differ from Recon3D's clean_name
        diff_names = [
            n for n in ext_names
            if n.lower().strip() != m.clean_name.lower().strip()
            and n.lower().strip() != m.name.lower().strip()
            and len(n) >= 3
        ]
        if diff_names:
            # Pick a realistic external synonym (weighted slightly toward earlier/common KEGG names)
            chosen = diff_names[0] if (len(diff_names) == 1 or rng.random() < 0.55) else rng.choice(diff_names[1:])
            source = "kegg_real_diff"
        else:
            chosen = ext_names[0]
            source = "kegg_real_same"

        rows.append(
            {
                "query": chosen,
                "true_base_id": m.base_id,
                "recon_name": m.name,
                "source": source,
                "has_external_db": "true",
            }
        )
        used_base_ids.add(m.base_id)

    # 2. Perturbed queries from unannotated (NO-DB) Recon3D metabolites (~400 entries)
    nodb_mets = [
        m for m in mets
        if not m.has_external_db
        and m.base_id not in used_base_ids
        and len(m.clean_name) >= 5
        and m.clean_name.lower() != m.base_id.lower()
    ]
    rng.shuffle(nodb_mets)

    for m in nodb_mets:
        if len(rows) >= target_size:
            break
        perturbed, ops = _perturb_nodb_name(m.clean_name, rng)
        rows.append(
            {
                "query": perturbed,
                "true_base_id": m.base_id,
                "recon_name": m.name,
                "source": f"nodb_perturbed:{ops}",
                "has_external_db": "false",
            }
        )
        used_base_ids.add(m.base_id)

    rng.shuffle(rows)
    return rows


def main() -> None:
    rows = build_dataset(target_size=1000, seed=42)
    with OUT_CSV.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["query", "true_base_id", "recon_name", "source", "has_external_db"],
        )
        writer.writeheader()
        writer.writerows(rows)

    n_kegg_diff = sum(1 for r in rows if r["source"] == "kegg_real_diff")
    n_kegg_same = sum(1 for r in rows if r["source"] == "kegg_real_same")
    n_nodb = sum(1 for r in rows if r["source"].startswith("nodb_perturbed"))
    print(f"Saved {len(rows)} test metabolites to {OUT_CSV}")
    print(f"  - KEGG real (different name from Recon3D): {n_kegg_diff}")
    print(f"  - KEGG real (same name as Recon3D):        {n_kegg_same}")
    print(f"  - NO-DB perturbed (realistic variants):    {n_nodb}")
    print("\nSample 15 test rows:")
    for r in rows[:15]:
        print(f"  [{r['source']:28s}] {r['query']!r}  ==>  {r['true_base_id']} ({r['recon_name']})")


if __name__ == "__main__":
    main()
