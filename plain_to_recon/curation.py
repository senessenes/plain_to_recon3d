"""Curator decisions: once a name has been decided, reconcile.py reuses the decision.

Store: a TSV (default curation/decisions.tsv), one decision per line, later lines win:
  name_key    the name with case and spacing unified; (+)/(-), primes and brackets are kept,
              so a decision never spreads to a different compound with a similar name
  query       the name as it was written
  decision    a Recon3D base id, or NONE (the compound is not in Recon3D)
  note        free text (optional)
  decided_at  date

Workflow:
  1. .venv/bin/python reconcile.py list.csv --review -o matches.csv
  2. a curator fills the `decision` column of the REVIEW rows (base id, or NONE; without --review:
     the rows with review_reasons); for AUTO rows
     a filled decision overrides the model too
  3. .venv/bin/python reconcile.py --import-decisions matches.csv
  4. the next run reports these names with status from the decision and source=curated
"""

from __future__ import annotations

from plain_to_recon.paths import ROOT

import csv
import re
import time
import unicodedata
from pathlib import Path

DEFAULT_STORE = ROOT / "curation" / "decisions.tsv"
NONE = "NONE"
FIELDS = ["name_key", "query", "decision", "note", "decided_at"]


def name_key(name: str) -> str:
    return re.sub(r"\s+", " ", unicodedata.normalize("NFKC", name or "")).strip().casefold()


class CurationStore:
    def __init__(self, path: str | Path = DEFAULT_STORE) -> None:
        self.path = Path(path)
        self.decisions: dict[str, str] = {}
        if self.path.exists():
            with self.path.open("r", encoding="utf-8", newline="") as f:
                for row in csv.DictReader(f, delimiter="\t"):
                    key = name_key(row.get("query") or row.get("name_key") or "")
                    if key and row.get("decision"):
                        self.decisions[key] = row["decision"].strip()

    def get(self, name: str) -> str | None:
        return self.decisions.get(name_key(name))

    def add(self, entries: list[tuple[str, str, str]]) -> None:
        """Append (query, decision, note) entries."""
        if not entries:
            return
        self.path.parent.mkdir(parents=True, exist_ok=True)
        new = not self.path.exists()
        with self.path.open("a", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            if new:
                w.writerow(FIELDS)
            today = time.strftime("%Y-%m-%d")
            for query, decision, note in entries:
                w.writerow([name_key(query), query, decision, note, today])
                self.decisions[name_key(query)] = decision


def import_decisions(review_file: Path, store: CurationStore, valid_ids: set[str]) -> tuple[int, list[str]]:
    """Read a reconcile.py output file with a filled `decision` column; returns (#added, problems)."""
    delim = "\t" if review_file.suffix.lower() == ".tsv" else ","
    entries, problems = [], []
    with review_file.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter=delim)
        if not reader.fieldnames or "query" not in reader.fieldnames or "decision" not in reader.fieldnames:
            raise SystemExit(f"{review_file} needs 'query' and 'decision' columns (a reconcile.py output file)")
        for i, row in enumerate(reader, start=2):
            decision = (row.get("decision") or "").strip()
            if not decision:
                continue
            if decision.upper() == NONE:
                decision = NONE
            elif decision not in valid_ids:
                problems.append(f"line {i}: {decision!r} is not a Recon3D base id (or NONE); skipped")
                continue
            entries.append((row["query"], decision, (row.get("note") or "").strip()))
    store.add(entries)
    return len(entries), problems
