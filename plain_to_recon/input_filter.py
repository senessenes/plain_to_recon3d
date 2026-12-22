"""Input pre-filter: repairs "," and "'" that an export replaced with "_" and "^".

    "2_3-Dihydroxybutanoic acid" -> "2,3-Dihydroxybutanoic acid"
    "2_2^-Bipyridine"            -> "2,2'-Bipyridine"
    "Glyceric acid_ TMS"         -> "Glyceric acid, TMS"

Left alone, because the character is meant there:
    TG(16:0_18:1_18:2)     lipid chains          glc__D, crm_hs        Recon3D ids
    x4_hydroxyproline      "_" for a space       0^{2,7}, Ca^2+        superscripts
    Tryptophan _mz205.09   instrument tags

Applied by query_rules.clean_query, i.e. to every name reconcile.py sees; the output keeps the
name as it was written. To see what would be changed in a file (first column):

  .venv/bin/python -m plain_to_recon.input_filter names.csv
"""

from __future__ import annotations

import csv
import re
import sys

_LOCANT = r"(?:\d+[A-Za-z]?|[A-Za-z]\d*)'*"
# 2^-, 5^,3^-  : a prime after a locant; not "^{", "^2" or a trailing charge
_PRIME_RE = re.compile(r"(?<=[0-9A-Za-z'^])\^(?=[\^',_)\]]|\s\w|-[A-Za-z0-9(\[])")
# 2_3, N_N, 5Z_8Z : between two locants; not between lipid chains (16:0_18:1) or m/z_RT numbers
_LOCANT_COMMA_RE = re.compile(rf"(?<![A-Za-z0-9:.])({_LOCANT})_(?=\s*{_LOCANT}(?![A-Za-z0-9:.]))")
# "acid_ TMS", "octane_ 2,2-", "acid_TMS"
_WORD_COMMA_RE = re.compile(r"(?<=[A-Za-z0-9)\]'])_(?=\s+(?!\d+:\d)\S|\d*\s*(?:TMS|TBDMS|MEOX)\b)", re.IGNORECASE)


_IDENTIFIER_RE = re.compile(r"[A-Za-z]{2,}\w*")  # cs_a_b_pre2, crm_hs


def repair_symbols(name: str) -> str:
    """The name with "_" / "^" read as "," / "'" where they stand for them."""
    if ("_" not in name and "^" not in name) or _IDENTIFIER_RE.fullmatch(name):
        return name
    s = _PRIME_RE.sub("'", name)
    s = _LOCANT_COMMA_RE.sub(r"\1,", s)
    return _WORD_COMMA_RE.sub(",", s)


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit("usage: python -m plain_to_recon.input_filter FILE")
    with open(sys.argv[1], encoding="utf-8-sig", newline="") as f:
        names = [row[0] for row in csv.reader(f, delimiter="\t" if sys.argv[1].lower().endswith(".tsv") else ",") if row]
    changed = [(n, repair_symbols(n)) for n in names if repair_symbols(n) != n]
    for old, new in changed:
        print(f"{old}  ->  {new}")
    print(f"{len(changed)} of {len(names)} lines changed", file=sys.stderr)


if __name__ == "__main__":
    main()
