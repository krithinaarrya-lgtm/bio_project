"""Build the gene-level dataset for H-D2.

H-D2: gene essentiality is enriched near the replication origin (oriC),
consistent with replication-associated gene dosage under fast growth.

Inputs (downloaded separately, see README):
  data/raw/genomic.gbff   RefSeq NC_000913.3, E. coli K-12 MG1655 (GCF_000005845.2)
  data/raw/PECData.dat    PEC essentiality calls, tab-separated

Output:
  data/processed/genes.csv

Design notes:
  * oriC is PARSED from the annotation's rep_origin feature, never hardcoded.
  * PEC coordinates (U00096.2) are deliberately DISCARDED. We join on b-number
    and take every coordinate from our own NC_000913.3 annotation, because the
    two sequence versions are not coordinate-identical.
"""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"

GBFF = RAW / "genomic.gbff"
PEC = RAW / "PECData.dat"

ACCESSION = "NC_000913.3"
BNUM_RE = re.compile(r"\bb\d{4}\b")
RPROT_RE = re.compile(r"^rp[lsm][A-Z]")

PEC_CLASS = {"1": "essential", "2": "nonessential", "3": "unknown"}


def fail(msg: str) -> None:
    sys.exit(f"ERROR: {msg}")


def load_record():
    record = next(SeqIO.parse(GBFF, "genbank"), None)
    if record is None:
        fail(f"no records parsed from {GBFF}")
    if ACCESSION not in record.id:
        fail(f"expected {ACCESSION}, got {record.id}")
    return record


def find_oric(record) -> tuple[int, int]:
    """Return (start, end) of oriC, 1-based inclusive, from the annotation."""
    hits = [f for f in record.features if f.type == "rep_origin"]
    if not hits:
        fail("no rep_origin feature in the annotation")
    named = [f for f in hits if "oriC" in " ".join(f.qualifiers.get("note", []))]
    feat = (named or hits)[0]
    if len(named) != 1 and len(hits) != 1:
        print(f"  WARNING: {len(hits)} rep_origin features, using the first", file=sys.stderr)
    return int(feat.location.start) + 1, int(feat.location.end)


def gc3(seq: Seq) -> float | None:
    """GC fraction at third codon positions. None if not a clean coding sequence."""
    if len(seq) < 6 or len(seq) % 3:
        return None
    third = str(seq[2::3]).upper()
    gc = third.count("G") + third.count("C")
    at = third.count("A") + third.count("T")
    return gc / (gc + at) if (gc + at) else None


def circular_origin_distance(midpoint: int, ori: int, length: int) -> tuple[float, int]:
    """Shortest distance from oriC around the circle, normalised to [0, 1].

    0.0 = at oriC, 1.0 = at the antipode (the geometric terminus).
    Returns (normalised distance, replichore) where replichore is +1 or -1.

    Using the antipode rather than the annotated dif site keeps this independent
    of a second coordinate; dif is checked separately in gc_skew.py.
    """
    delta = (midpoint - ori) % length
    if delta <= length / 2:
        return delta / (length / 2), 1
    return (length - delta) / (length / 2), -1


def collect_genes(record, ori_mid: int, genome_len: int) -> dict[str, dict]:
    """One row per protein-coding gene, keyed by locus tag."""
    cds_by_tag: dict[str, object] = {}
    for feat in record.features:
        if feat.type != "CDS":
            continue
        tags = feat.qualifiers.get("locus_tag", [])
        if tags:
            cds_by_tag.setdefault(tags[0], feat)

    mobile_spans = [
        (int(f.location.start), int(f.location.end))
        for f in record.features
        if f.type in {"mobile_element", "repeat_region"}
    ]

    genes: dict[str, dict] = {}
    skipped_pseudo = 0
    for feat in record.features:
        if feat.type != "gene":
            continue
        tags = feat.qualifiers.get("locus_tag", [])
        if not tags:
            continue
        tag = tags[0]
        if "pseudo" in feat.qualifiers:
            skipped_pseudo += 1
            continue
        cds = cds_by_tag.get(tag)
        if cds is None:
            continue  # RNA gene, not protein-coding

        start = int(feat.location.start) + 1
        end = int(feat.location.end)
        midpoint = (start + end) // 2
        norm_dist, replichore = circular_origin_distance(midpoint, ori_mid, genome_len)

        try:
            coding = cds.extract(record.seq)
        except Exception:
            coding = None

        name = (feat.qualifiers.get("gene") or [""])[0]
        genes[tag] = {
            "locus_tag": tag,
            "gene": name,
            "start": start,
            "end": end,
            "strand": 1 if feat.location.strand == 1 else -1,
            "midpoint": midpoint,
            "length_bp": end - start + 1,
            "norm_oric_distance": round(norm_dist, 6),
            "replichore": replichore,
            "gc3": round(g, 6) if coding is not None and (g := gc3(coding)) is not None else "",
            "is_ribosomal_protein": int(bool(RPROT_RE.match(name))),
            "in_mobile_element": int(any(s < end and start - 1 < e for s, e in mobile_spans)),
        }

    print(f"  protein-coding genes: {len(genes)} (skipped {skipped_pseudo} pseudogenes)")
    return genes


def load_pec() -> dict[str, str]:
    """Map b-number -> essentiality class. Coordinates are intentionally ignored."""
    calls: dict[str, str] = {}
    counts = {"essential": 0, "nonessential": 0, "unknown": 0}
    no_bnum = 0

    with PEC.open(encoding="ascii", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        if not header[0].startswith("Orf ID"):
            fail(f"unexpected PEC header: {header[:3]}")
        for row in reader:
            if len(row) < 10:
                continue
            feature_type, alt_names, class_code = row[1], row[3], row[9]
            if feature_type != "1":  # protein-coding only
                continue
            label = PEC_CLASS.get(class_code)
            if label is None:
                continue
            match = BNUM_RE.search(alt_names)
            if not match:
                no_bnum += 1
                continue
            bnum = match.group(0)
            if bnum in calls and calls[bnum] != label:
                print(f"  WARNING: {bnum} has conflicting PEC calls", file=sys.stderr)
            calls[bnum] = label
            counts[label] += 1

    print(f"  PEC protein-coding rows with a b-number: {len(calls)}")
    print(f"    essential {counts['essential']}, nonessential {counts['nonessential']}, "
          f"unknown {counts['unknown']}")
    if no_bnum:
        print(f"    {no_bnum} rows dropped: no b-number in 'Alternative name'")
    return calls


def main() -> None:
    for path in (GBFF, PEC):
        if not path.exists():
            fail(f"missing input {path}")

    print("Parsing annotation ...")
    record = load_record()
    genome_len = len(record.seq)
    ori_start, ori_end = find_oric(record)
    ori_mid = (ori_start + ori_end) // 2
    print(f"  {record.id}  {genome_len:,} bp")
    print(f"  oriC (from rep_origin): {ori_start:,}-{ori_end:,}  midpoint {ori_mid:,}")

    genes = collect_genes(record, ori_mid, genome_len)

    print("Parsing PEC ...")
    calls = load_pec()

    print("Joining on b-number ...")
    matched = unmatched = 0
    for tag, row in genes.items():
        label = calls.get(tag)
        row["pec_class"] = label or ""
        if label:
            matched += 1
        else:
            unmatched += 1

    coverage = matched / len(genes) if genes else 0
    print(f"  matched {matched}, unmatched {unmatched}  ({coverage:.1%} coverage)")
    if coverage < 0.90:
        print("  WARNING: coverage below 90%, check identifier handling", file=sys.stderr)

    PROCESSED.mkdir(parents=True, exist_ok=True)
    out = PROCESSED / "genes.csv"
    fields = [
        "locus_tag", "gene", "start", "end", "strand", "midpoint", "length_bp",
        "norm_oric_distance", "replichore", "gc3", "is_ribosomal_protein",
        "in_mobile_element", "pec_class",
    ]
    with out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for row in sorted(genes.values(), key=lambda r: r["start"]):
            writer.writerow(row)

    analysable = sum(1 for r in genes.values() if r["pec_class"] in {"essential", "nonessential"})
    print(f"\nWrote {out}")
    print(f"  {len(genes)} rows, {analysable} with a usable essential/nonessential call")

    meta = PROCESSED / "provenance.txt"
    meta.write_text(
        f"accession\t{record.id}\n"
        f"genome_length_bp\t{genome_len}\n"
        f"oric_start\t{ori_start}\noric_end\t{ori_end}\noric_midpoint\t{ori_mid}\n"
        f"protein_coding_genes\t{len(genes)}\n"
        f"pec_matched\t{matched}\npec_unmatched\t{unmatched}\n"
        f"analysable_genes\t{analysable}\n",
        encoding="utf-8",
    )
    print(f"Wrote {meta}")


if __name__ == "__main__":
    main()
