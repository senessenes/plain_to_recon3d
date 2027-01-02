"""Targeted check for nucleotide names (Recon3D names most nucleotides only by abbreviation: GDP, DGDP...).

Queries: every ChEBI synonym of the Recon3D nucleotides whose clean name is an abbreviation
(ATP, DGDP, CAMP, DTMP, ...), written by ChEBI curators, not by our rules. Evaluated with the
ChEBI layer OFF so the system cannot look the answer up; a name is skipped if it is ambiguous
(the same normalized synonym belongs to several of these metabolites).

  .venv/bin/python scripts/eval/eval_nucleotides.py [--no-query-rules]
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import argparse
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

from plain_to_recon.chem_normalizer import normalize_text
from reconcile import Reconciler

NUCLEOTIDE_ABBREV_RE = re.compile(r"^(?:D?[AGCUITX][MDT]P|C[AGCUIT]MP)$")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-query-rules", action="store_true")
    args = ap.parse_args()

    rec = Reconciler(use_chebi=False, recon="bigg", query_rules=not args.no_query_rules)
    nuc = {m.base_id for m in rec.metabolites if NUCLEOTIDE_ABBREV_RE.match(m.clean_name.replace(" ", ""))}
    chebi = json.loads((ROOT / "data" / "recon3d_chebi_synonyms.json").read_text(encoding="utf-8"))
    owners: dict[str, set[str]] = defaultdict(set)
    first: dict[str, str] = {}
    for bid in nuc:
        for syn in chebi.get(bid, []):
            k = normalize_text(syn)
            owners[k].add(bid)
            first.setdefault(k, syn)
    queries = [(first[k], next(iter(b))) for k, b in owners.items() if len(b) == 1]
    names = [q for q, _ in queries]
    lists, _ = rec.score(names)
    tau = rec.tau["greedy"]
    ok = top1 = 0
    confusions: Counter = Counter()
    wrong = []
    for (q, gold), cl in zip(queries, lists):
        pred, p = cl[0] if cl else (None, 0.0)
        top1 += pred == gold
        ok += pred == gold and p >= tau
        if pred != gold:
            confusions[(gold, pred)] += 1
            wrong.append((q, gold, pred, p))
    n = len(queries)
    print(f"{len(nuc)} abbreviation-named nucleotides, {n} unambiguous ChEBI synonyms (ChEBI layer OFF, query rules {'off' if args.no_query_rules else 'on'})")
    print(f"Top-1 {100*top1/n:.1f}%   matched correctly at tau={tau:.2f}: {100*ok/n:.1f}%")
    print("Most frequent confusions (gold -> predicted):", confusions.most_common(10))
    for q, g, pr, p in sorted(wrong, key=lambda x: x[1])[:40]:
        print(f"   {q[:60]:60s} gold={g:6s} pred={pr} p={p:.2f}")


if __name__ == "__main__":
    main()
