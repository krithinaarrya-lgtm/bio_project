"""
Rebuild ecoli-guides.html from the template plus real NCBI reference data.

Run it from this folder with:    py build.py

It needs nothing installed beyond Python itself: every import below is part of
the standard library, so there is no pip install step.

What it does, in order:
  1. Downloads the E. coli K-12 MG1655 genome and gene annotation from NCBI,
     unless they are already sitting in the data/ folder from a previous run.
  2. Checks the genome really is what NCBI says it is.
  3. Packs the genome two bits per base and base64-encodes it, so 4.6 million
     bases fit inside a single HTML file.
  4. Pulls the named protein-coding genes out of the annotation.
  5. Drops both into the template and writes ecoli-guides.html one folder up.

The finished page has to carry the genome INSIDE it. A page opened by
double-clicking (a file:// URL) is not allowed to read a sibling file, so a
separate genome.txt would simply fail to load when offline.
"""

import base64
import gzip
import json
import re
import shutil
import sys
import urllib.request
from pathlib import Path

# --- Where the data comes from -----------------------------------------
# Assembly GCF_000005845.2 (ASM584v2) is the current RefSeq assembly for
# Escherichia coli K-12 substr. MG1655. Its single chromosome is NC_000913.3.
NCBI_DIR = ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/"
            "GCF_000005845.2_ASM584v2")
FASTA_NAME = "GCF_000005845.2_ASM584v2_genomic.fna.gz"
GFF_NAME = "GCF_000005845.2_ASM584v2_genomic.gff.gz"

ACCESSION = "NC_000913.3"
EXPECTED_LENGTH = 4_641_652          # what NCBI publishes for this assembly

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"                 # download cache, not committed to git
TEMPLATE = HERE / "ecoli-guides.template.html"
OUTPUT = HERE.parent / "ecoli-guides.html"

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def download(filename):
    """Fetch one file from NCBI into data/, skipping it if already there."""
    DATA.mkdir(exist_ok=True)
    target = DATA / filename
    if target.exists():
        print(f"  cached    {filename}  ({target.stat().st_size:,} bytes)")
        return target
    url = f"{NCBI_DIR}/{filename}"
    print(f"  fetching  {filename} ...")
    # A plain generic User-Agent. Never put personal details in an outgoing
    # request just because a server asks automated clients to identify itself.
    request = urllib.request.Request(url, headers={"User-Agent": "crispr-tool/1.0"})
    with urllib.request.urlopen(request, timeout=180) as response, open(target, "wb") as out:
        shutil.copyfileobj(response, out)
    print(f"            {target.stat().st_size:,} bytes")
    return target


def read_genome(path):
    """Read the gzipped FASTA and return the sequence as one plain string."""
    pieces = []
    header = None
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    raise SystemExit("Expected a single sequence record, found more than one.")
                header = line[1:].strip()
            else:
                pieces.append(line.strip())
    sequence = "".join(pieces)
    if header is None or not header.startswith(ACCESSION):
        raise SystemExit(f"Expected the record to be {ACCESSION}, got: {header}")
    print(f"  record    {header}")
    return sequence


def check_genome(sequence):
    """Fail loudly if the download is not the genome we think it is."""
    if len(sequence) != EXPECTED_LENGTH:
        raise SystemExit(
            f"Genome length is {len(sequence):,}, expected {EXPECTED_LENGTH:,}. "
            "NCBI may have published a new assembly version; check before trusting this."
        )
    extra = set(sequence) - set(BASES)
    if extra:
        raise SystemExit(f"Unexpected characters in the sequence: {sorted(extra)}")
    gc = sum(1 for b in sequence if b in "GC") * 100 / len(sequence)
    print(f"  length    {len(sequence):,} bases  (matches NCBI)")
    print(f"  alphabet  pure ACGT, no ambiguity codes")
    print(f"  GC        {gc:.2f}%  (published value is about 50.8%)")


def pack_two_bit(sequence):
    """
    Squeeze the genome to two bits per base: A=0 C=1 G=2 T=3, four bases to a
    byte, most significant pair first. Nothing is lost because the sequence
    contains only the four bases. 4.6 million bases become 1.1 MB, and
    base64 brings that back up to about 1.5 MB of text for the HTML file.
    """
    code = {"A": 0, "C": 1, "G": 2, "T": 3}
    packed = bytearray((len(sequence) + 3) // 4)
    for i, base in enumerate(sequence):
        packed[i >> 2] |= code[base] << (6 - 2 * (i & 3))
    return base64.b64encode(bytes(packed)).decode("ascii")


def read_genes(path):
    """
    Pull the named protein-coding genes out of the GFF3 annotation.

    GFF3 is tab separated. Column 3 is the feature type, columns 4 and 5 are
    the start and end (1-based and inclusive at BOTH ends, unlike Python's
    slicing), column 7 is the strand, and column 9 is a pile of key=value
    attributes separated by semicolons.
    """
    genes = []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attributes = fields[8]
            if "gene_biotype=protein_coding" not in attributes:
                continue
            name = re.search(r"Name=([^;]+)", attributes)
            locus = re.search(r"locus_tag=([^;]+)", attributes)
            if not name:
                continue
            genes.append({
                "n": name.group(1),
                "t": locus.group(1) if locus else "",
                "s": int(fields[3]),
                "e": int(fields[4]),
                "d": fields[6],
            })
    print(f"  genes     {len(genes):,} named protein-coding genes")
    return genes


def reverse_complement(sequence):
    """
    The two DNA strands pair A-with-T and C-with-G and run in opposite
    directions, so the partner of a sequence is each base swapped for its
    partner AND the whole thing read backwards.
    """
    return sequence.translate(COMPLEMENT)[::-1]


def check_open_reading_frames(sequence, genes):
    """
    The strongest check available without doing an experiment: read some
    well-known genes straight out of the genome and confirm each is a real
    open reading frame. This only passes if the sequence, the annotation
    coordinates, the 1-based-to-0-based conversion and the reverse
    complement all agree with each other.
    """
    wanted = ["thrA", "araC", "ftsZ", "lacZ", "lacY", "galK", "recA", "tolC", "dnaA"]
    by_name = {g["n"]: g for g in genes}
    all_ok = True
    for name in wanted:
        gene = by_name.get(name)
        if gene is None:
            print(f"  {name:<6} MISSING from the annotation")
            all_ok = False
            continue
        # GFF is 1-based inclusive; Python slices are 0-based and exclusive.
        forward = sequence[gene["s"] - 1:gene["e"]]
        cds = reverse_complement(forward) if gene["d"] == "-" else forward
        in_frame = len(cds) % 3 == 0
        good_start = cds[:3] in ("ATG", "GTG", "TTG")
        good_stop = cds[-3:] in ("TAA", "TAG", "TGA")
        ok = in_frame and good_start and good_stop
        all_ok = all_ok and ok
        print(f"  {name:<6} {gene['d']} {len(cds):>5} bp  start {cds[:3]}  stop {cds[-3:]}  "
              f"{'valid ORF' if ok else 'PROBLEM'}")
    if not all_ok:
        raise SystemExit("At least one gene did not read out as a valid ORF. Stopping.")


def main():
    print(f"Building {OUTPUT.name}\n")

    print("Data:")
    fasta_path = download(FASTA_NAME)
    gff_path = download(GFF_NAME)

    print("\nGenome:")
    sequence = read_genome(fasta_path)
    check_genome(sequence)

    print("\nAnnotation:")
    genes = read_genes(gff_path)

    print("\nOpen reading frame check:")
    check_open_reading_frames(sequence, genes)

    print("\nPacking:")
    genome_b64 = pack_two_bit(sequence)
    print(f"  base64    {len(genome_b64):,} characters")
    # Separators without spaces keep the embedded JSON as small as possible.
    genes_json = json.dumps(genes, separators=(",", ":"))
    print(f"  genes     {len(genes_json):,} characters of JSON")

    print("\nWriting:")
    if not TEMPLATE.exists():
        raise SystemExit(f"Template not found: {TEMPLATE}")
    template = TEMPLATE.read_text(encoding="utf-8")
    for token in ("__GENOME_B64__", "__GENES_JSON__"):
        if template.count(token) != 1:
            raise SystemExit(f"Template should contain {token} exactly once.")
    page = template.replace("__GENOME_B64__", genome_b64).replace("__GENES_JSON__", genes_json)
    OUTPUT.write_text(page, encoding="utf-8", newline="\n")
    size_mb = OUTPUT.stat().st_size / (1024 * 1024)
    print(f"  {OUTPUT}")
    print(f"  {size_mb:.2f} MB\n")
    print("Done. Open the file in a browser; the self-tests report in the footer.")


if __name__ == "__main__":
    sys.exit(main())
