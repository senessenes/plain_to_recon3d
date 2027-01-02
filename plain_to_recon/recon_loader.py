"""Recon3D JSON loader and compartment deduplicator."""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path

from plain_to_recon.chem_normalizer import OPAQUE_ID_RE
from plain_to_recon.paths import ROOT

DATA_DIR = ROOT / "data"
RECON_VERSIONS = ("3.01", "bigg")


# Trailing embedded organic formula like "C3H12N2", "C9H9O4" or "C62H88CoN13O14P" that does
# not exactly equal the record's own formula. It must start with carbon AND hydrogen counts:
# a looser "any element symbols" pattern also matched real name parts such as "CoA", "GMP",
# "UMP", "III", "IX", "ER", "PA6" and "F2A" ("Uroporphyrinogen III" -> "Uroporphyrinogen").
_TRAILING_FORMULA_RE = re.compile(r"\s+C\d*H\d+(?:[A-Z][a-z]?\d*)*\s*$")
# Duplicated short token like "H2O H2O", "CO2 CO2", "O2 O2"
_DUP_TOKEN_RE = re.compile(r"^(\S+)\s+\1$", re.IGNORECASE)


@dataclass
class ReconMetabolite:
    base_id: str
    name: str
    clean_name: str
    formula: str = ""
    charge: int = 0
    compartments: list[str] = field(default_factory=list)
    annotations: dict[str, list[str]] = field(default_factory=dict)

    @property
    def has_external_db(self) -> bool:
        return any(
            k not in ("bigg.metabolite", "sbo") for k in self.annotations
        )


def clean_recon_name(raw_name: str, formula: str = "") -> str:
    """Remove common Recon3D naming artifacts while preserving chemical meaning."""
    name = (raw_name or "").strip()
    if not name:
        return ""

    # Fix duplicated formulas/names like "H2O H2O" -> "H2O"
    m = _DUP_TOKEN_RE.match(name)
    if m:
        name = m.group(1)

    # Remove trailing formula if it matches the metabolite's formula or looks like one
    if formula and name.endswith(" " + formula) and len(name) > len(formula) + 2:
        name = name[: -len(formula)].strip()
    else:
        stripped = _TRAILING_FORMULA_RE.sub("", name).strip()
        if len(stripped) >= 3:
            name = stripped

    # Remove "Homo Sapiens" organism suffix noise
    name = re.sub(r"\bHomo\s+Sapiens\b", "", name, flags=re.IGNORECASE).strip()
    # Collapse multiple spaces
    name = re.sub(r"\s{2,}", " ", name).strip(" ,;-")
    return name


# Opaque numeric IDs (HC01406, CE1352, M01389, C04805) carry no lexical meaning
_OPAQUE_ID_RE = OPAQUE_ID_RE


def format_candidate_text(m: ReconMetabolite) -> str:
    """Format Recon3D metabolite for Cross-Encoder, appending informative BiGG IDs."""
    name = m.clean_name or m.name
    bid = m.base_id.replace("__", "-")
    if (
        bid
        and not _OPAQUE_ID_RE.match(m.base_id)
        and bid.lower() != name.lower()
        and len(bid) <= 14
    ):
        return f"{name} ({bid})"
    return name


def load_recon_version(version: str = "3.01") -> list[ReconMetabolite]:
    """"bigg": Recon3D as in BiGG (2,797 compounds). "3.01": these, in the same order, and after them the compounds that
    only Recon3D 3.01 has (scripts/data/build_recon301.py)."""
    if version not in RECON_VERSIONS:
        raise ValueError(f"Recon3D version must be one of {RECON_VERSIONS}")
    mets = load_recon3d(DATA_DIR / "Recon3D.json")
    return mets + load_recon3d(DATA_DIR / "recon3d_301_extra.json") if version == "3.01" else mets


def load_recon3d(json_path: str | Path) -> list[ReconMetabolite]:
    """Load Recon3D JSON and collapse compartmented entries into base metabolites."""
    path = Path(json_path)
    with path.open("r", encoding="utf-8") as f:
        data = json.load(f)

    by_base: dict[str, ReconMetabolite] = {}
    for entry in data.get("metabolites", []):
        mid: str = entry["id"]
        comp: str = entry.get("compartment", "")
        if comp and mid.endswith("_" + comp):
            base_id = mid[: -(len(comp) + 1)]
        else:
            base_id = mid

        if base_id not in by_base:
            raw_name = entry.get("name", "") or base_id
            formula = entry.get("formula", "") or ""
            ann = {
                k: v if isinstance(v, list) else [v]
                for k, v in entry.get("annotation", {}).items()
            }
            by_base[base_id] = ReconMetabolite(
                base_id=base_id,
                name=raw_name,
                clean_name=clean_recon_name(raw_name, formula),
                formula=formula,
                charge=int(entry.get("charge") or 0),
                compartments=[comp] if comp else [],
                annotations=ann,
            )
        else:
            if comp and comp not in by_base[base_id].compartments:
                by_base[base_id].compartments.append(comp)

    return list(by_base.values())
