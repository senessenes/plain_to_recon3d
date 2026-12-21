"""Interactive/benchmark demo for the Stage 1 Recon3D candidate pre-filter."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # project root (scripts/<group>/<script>.py)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import sys
import time
from pathlib import Path

from plain_to_recon.prefilter import ReconPrefilter
from plain_to_recon.recon_loader import load_recon3d

DATA_PATH = ROOT / "data" / "Recon3D.json"

TEST_QUERIES = [
    "Palmitoyl-CoA",
    "C16:0-CoA",
    "Palmitic acid",
    "Palmitoylcarnitine",
    "Oleoyl-CoA",
    "3-keto-octanoyl-CoA",
    "D-glucose",
    "Glucose 6-phosphate",
    "L-glutamic acid",
    "alpha-ketoglutarate",
    "Vitamin C",
    "Sodium pyruvate",
    "ATP",
    "NADPH",
    "17-alpha-hydroxypregnenolone sulfate",
    "24R,25-Dihydroxyvitamin D2",
]


def format_markers(c) -> str:
    ms = c.marker_score
    parts: list[str] = []
    matched = ms.matched_tier1 + ms.matched_tier2
    mismatched = ms.mismatched_tier1 + ms.mismatched_tier2
    if matched:
        parts.append("+" + ",".join(matched))
    if mismatched:
        parts.append("-" + ",".join(mismatched))
    return " ".join(parts) if parts else "neutral"


def main() -> None:
    t0 = time.perf_counter()
    mets = load_recon3d(DATA_PATH)
    pf = ReconPrefilter(mets)
    t_build = time.perf_counter() - t0

    print(
        f"Loaded {len(mets)} unique base Recon3D metabolites "
        f"({pf.num_variants} indexed variants) in {t_build:.2f}s.\n"
    )

    queries = sys.argv[1:] if len(sys.argv) > 1 else TEST_QUERIES
    top_k = 5

    t_q0 = time.perf_counter()
    for q in queries:
        results = pf.search(q, top_k=top_k)
        print(f"=== Query: {q!r} ===")
        for rank, c in enumerate(results, 1):
            db_tag = "DB" if c.has_external_db else "NO-DB"
            print(
                f"  {rank}. [{c.base_id:15s}] ({db_tag:5s}) "
                f"final={c.final_score:+.3f} (kmer={c.kmer_score:.3f}, mkr={c.marker_score.adjustment:+.2f}) "
                f"| {c.recon_name}  [{format_markers(c)}]"
            )
        print()

    elapsed_ms = (time.perf_counter() - t_q0) * 1000
    print(
        f"Ran {len(queries)} queries in {elapsed_ms:.1f} ms "
        f"({elapsed_ms / max(len(queries), 1):.1f} ms/query)."
    )


if __name__ == "__main__":
    main()
