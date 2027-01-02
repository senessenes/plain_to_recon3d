"""Synonym dictionary v4: v3 plus the Recon3D code and the Recon3D name of every metabolite.

  .venv/bin/python scripts/data/build_synonyms_v4.py    # -> data/recon3d_synonyms_v4.json

v3 lists only metabolites with another name (2,163 of 2,797) and leaves out what Recon3D itself writes. In v4 each
metabolite has an entry: [code, name as in Recon3D.json, *names of v3]. The first two are read apart from the other
names (name_evidence.split_recon_entries): a code counts only as written, because "NAC" is N-acetylcysteine and nac is
nicotinate. A v3 name that is spelled like the code ("urea") stays in the list: it is a name too.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from plain_to_recon.recon_loader import load_recon3d

DATA = ROOT / "data"


def main() -> None:
    mets = load_recon3d(DATA / "Recon3D.json")
    v3: dict[str, list[str]] = json.loads((DATA / "recon3d_synonyms_v3.json").read_text(encoding="utf-8"))
    out = {m.base_id: [m.base_id, m.name, *v3.get(m.base_id, [])] for m in mets}
    assert not (lost := set(v3) - set(out)), lost
    (DATA / "recon3d_synonyms_v4.json").write_text(json.dumps(out, ensure_ascii=False), encoding="utf-8")
    print(f"v3: {len(v3)} metabolites | v4: {len(out)} of {len(mets)}, {sum(map(len, out.values()))} entries; "
          f"{sum(len(ns) == 2 for ns in out.values())} metabolites have only their code and Recon3D name")


if __name__ == "__main__":
    main()
