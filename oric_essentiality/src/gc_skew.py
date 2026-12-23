"""Independent validation of the oriC coordinate using cumulative GC skew.

The annotation's rep_origin feature is one line of evidence. Cumulative GC skew
is a second, derived from the sequence alone: in E. coli the leading strand is
G-rich, so the cumulative skew should turn at the origin and again at the
terminus. If the sequence-derived extremum lands on the annotated oriC, the
coordinate handling in build_dataset.py is sound. If it does not, something is
wrong before any model is fitted.

Output:
  results/gc_skew.png
  results/gc_skew.txt
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO

ROOT = Path(__file__).resolve().parent.parent
GBFF = ROOT / "data" / "raw" / "genomic.gbff"
RESULTS = ROOT / "results"

WINDOW = 10_000
DIF_PUBLISHED = 1_588_774  # dif site, for reference only; not used in the model


def main() -> None:
    if not GBFF.exists():
        sys.exit(f"ERROR: missing {GBFF}")

    record = next(SeqIO.parse(GBFF, "genbank"))
    seq = str(record.seq).upper()
    genome_len = len(seq)

    ori = [f for f in record.features if f.type == "rep_origin"]
    if not ori:
        sys.exit("ERROR: no rep_origin feature")
    ori_mid = (int(ori[0].location.start) + 1 + int(ori[0].location.end)) // 2

    starts = np.arange(0, genome_len - WINDOW + 1, WINDOW)
    skew = np.empty(len(starts))
    for i, s in enumerate(starts):
        window = seq[s:s + WINDOW]
        g, c = window.count("G"), window.count("C")
        skew[i] = (g - c) / (g + c) if (g + c) else 0.0

    cumulative = np.cumsum(skew)
    centres = starts + WINDOW // 2

    min_pos = int(centres[int(np.argmin(cumulative))])
    max_pos = int(centres[int(np.argmax(cumulative))])

    # Whichever extremum is nearer the annotated origin is the origin estimate.
    def circular_gap(a: int, b: int) -> int:
        d = abs(a - b) % genome_len
        return int(min(d, genome_len - d))

    if circular_gap(min_pos, ori_mid) <= circular_gap(max_pos, ori_mid):
        ori_est, ter_est = min_pos, max_pos
    else:
        ori_est, ter_est = max_pos, min_pos

    ori_error = circular_gap(ori_est, ori_mid)
    ter_error = circular_gap(ter_est, DIF_PUBLISHED)
    tolerance = 2 * WINDOW

    lines = [
        f"accession                {record.id}",
        f"genome length            {genome_len:,} bp",
        f"window size              {WINDOW:,} bp",
        "",
        f"annotated oriC midpoint  {ori_mid:,}",
        f"GC-skew origin estimate  {ori_est:,}",
        f"  discrepancy            {ori_error:,} bp",
        f"  within {tolerance:,} bp tolerance   {'PASS' if ori_error <= tolerance else 'FAIL'}",
        "",
        f"published dif site       {DIF_PUBLISHED:,}",
        f"GC-skew terminus est.    {ter_est:,}",
        f"  discrepancy            {ter_error:,} bp",
        "",
        "Note: the terminus estimate is expected to be looser than the origin",
        "estimate. The replication terminus is a broad trap region bounded by Ter",
        "sites, not a single point, so agreement to within tens of kb is normal.",
    ]
    report = "\n".join(lines)
    print(report)

    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "gc_skew.txt").write_text(report + "\n", encoding="utf-8")

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 6.5), sharex=True)
    mb = centres / 1e6

    ax1.plot(mb, skew, lw=0.6, color="#555555")
    ax1.axhline(0, lw=0.6, color="black")
    ax1.set_ylabel("GC skew (G-C)/(G+C)")
    ax1.set_title(f"GC skew, {record.id} ({WINDOW // 1000} kb windows)")

    ax2.plot(mb, cumulative, lw=1.4, color="#1f4e79")
    ax2.axvline(ori_mid / 1e6, color="#c0392b", ls="--", lw=1.2,
                label=f"annotated oriC ({ori_mid / 1e6:.3f} Mb)")
    ax2.axvline(ori_est / 1e6, color="#e67e22", ls=":", lw=1.6,
                label=f"skew origin estimate ({ori_est / 1e6:.3f} Mb)")
    ax2.axvline(ter_est / 1e6, color="#27ae60", ls=":", lw=1.6,
                label=f"skew terminus estimate ({ter_est / 1e6:.3f} Mb)")
    ax2.set_xlabel("genome position (Mb)")
    ax2.set_ylabel("cumulative GC skew")
    ax2.legend(fontsize=8, frameon=False)

    for ax in (ax1, ax2):
        ax.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    fig.savefig(RESULTS / "gc_skew.png", dpi=150)
    print(f"\nWrote {RESULTS / 'gc_skew.png'}")

    if ori_error > tolerance:
        sys.exit("FAIL: GC-skew origin does not agree with the annotated oriC")


if __name__ == "__main__":
    main()
