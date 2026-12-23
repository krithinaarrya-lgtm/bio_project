# Source for ecoli-guides.html

The finished page, `../ecoli-guides.html`, has the whole 4.6 Mb *E. coli*
genome embedded in it as one 1.5-million-character line. That makes it awkward
to read in an editor. This folder holds the readable version.

- `ecoli-guides.template.html` — the actual source. Same code as the finished
  page, but with `__GENOME_B64__` and `__GENES_JSON__` where the data goes.
  Longest line is 127 characters, so any editor handles it.
- `build.py` — downloads the data from NCBI and fills in those two slots.

## Rebuilding

```
py build.py
```

Nothing needs installing: `build.py` uses only the Python standard library.
The first run downloads about 1.8 MB from NCBI into `data/`; later runs reuse
it. The script refuses to continue if the genome is not exactly 4,641,652
bases, if it contains anything but A/C/G/T, or if nine known genes do not read
out of the sequence as valid open reading frames.

The output is byte-for-byte reproducible: the same inputs give the same file.

## Why the genome is embedded rather than loaded

A page opened by double-clicking has a `file://` address, and browsers do not
let such a page read a sibling file. A separate `genome.txt` would fail to
load exactly when the page is used the way it is meant to be used — offline,
with no server. So the genome is packed two bits per base, base64-encoded and
written into the page itself.

## Data source

*Escherichia coli* K-12 substr. MG1655, NCBI RefSeq assembly
GCF_000005845.2 (ASM584v2), chromosome NC_000913.3, with the RefSeq GFF3 gene
annotation for the same assembly. Sequence originally from Blattner *et al.*,
*Science* 1997.
