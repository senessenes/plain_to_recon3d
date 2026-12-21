"""Download the KEGG compound name list into data/kegg_compounds.tsv.

The file is not in the git repository: KEGG data is copyright Kanehisa Laboratories, and the KEGG
REST API is provided "only for academic use by academic users" (https://www.kegg.jp/kegg/legal.html,
https://www.kegg.jp/kegg/rest/). Non-academic use needs a commercial license. Run this only if those
terms allow your use.

It is needed only to retrain the cross-encoder (scripts/train/prepare_ce_data.py) and to rebuild the
historical synthetic test set (scripts/data/build_test_dataset.py); reconcile.py does not use it.

One request to https://rest.kegg.jp/list/compound. KEGG is updated continuously: a new download
can differ from the copy the published model was trained on (19,713 compounds, C00001-C23280).

  .venv/bin/python scripts/data/fetch_kegg_compounds.py
  .venv/bin/python scripts/data/fetch_kegg_compounds.py --force          # overwrite an existing file
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import argparse  # noqa: E402
import re  # noqa: E402
import urllib.request  # noqa: E402

URL = "https://rest.kegg.jp/list/compound"
OUT = ROOT / "data" / "kegg_compounds.tsv"
TRAINED_ON = 19713  # compounds in the copy the published model was trained on
_LINE_RE = re.compile(r"^(?:cpd:)?(C\d{5})\t(.+)$")


def parse(text: str) -> list[tuple[str, str]]:
    """KEGG list/compound response -> [(C00001, 'H2O; Water'), ...]. Raises on an unexpected line."""
    rows = []
    for i, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        m = _LINE_RE.match(line.rstrip("\r"))
        if not m:
            raise ValueError(f"line {i}: unexpected format: {line[:80]!r}")
        rows.append((m.group(1), m.group(2).strip()))
    if not rows:
        raise ValueError("empty response")
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--force", action="store_true", help="overwrite an existing file")
    args = ap.parse_args()

    if args.out.exists() and not args.force:
        raise SystemExit(f"{args.out} exists; pass --force to overwrite it")
    print("KEGG REST API: academic use by academic users only (https://www.kegg.jp/kegg/legal.html)")
    req = urllib.request.Request(URL, headers={"User-Agent": "plain-to-recon/1.0"})
    with urllib.request.urlopen(req, timeout=120) as resp:
        text = resp.read().decode("utf-8")
    rows = parse(text)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    tmp = args.out.with_suffix(".tmp")
    tmp.write_text("".join(f"{cid}\t{names}\n" for cid, names in rows), encoding="utf-8")
    tmp.replace(args.out)
    print(f"{len(rows)} compounds ({rows[0][0]}-{rows[-1][0]}) -> {args.out}")
    if len(rows) != TRAINED_ON:
        print(f"note: the published model was trained on a copy with {TRAINED_ON} compounds; "
              "retraining with this one will not reproduce it exactly")


if __name__ == "__main__":
    main()
