# H-D2 — Gene essentiality and distance from the replication origin in *E. coli*

Does gene essentiality cluster near the replication origin (*oriC*) in
*Escherichia coli* K-12 MG1655?

## Hypothesis

**H-D2.** Essentiality is enriched among genes near *oriC*, consistent with
replication-associated gene dosage: under fast growth, multifork replication
gives origin-proximal genes a higher average copy number.

**Null.** Essentiality is uniform with respect to normalised replichore
distance from *oriC* — formally, β(distance) = 0 in a logistic model.

## Result, in short

The positional gradient is real and robust, **but it is not a monotone decline
from the origin**, so the naive dosage reading does not survive contact with
the data.

| | |
|---|---|
| β(distance) | −1.399 (SE 0.224), p = 4.0 × 10⁻¹⁰ |
| Odds ratio, *oriC* → terminus | 0.247 |
| Essentiality, nearest decile to *oriC* | 6.3% |
| Essentiality, terminus decile | 1.9% |
| Pseudo R² | 0.025 |

Three controls all pass: the effect survives excluding ribosomal proteins
(β = −0.980, p = 4.0 × 10⁻⁵), appears on **both** replichores, and vanishes
under label permutation (0 of 500 permutations reached the observed value).

**The important caveat.** Binned rates peak at 0.2–0.4 of the replichore
(14.5% and 14.6%), *not* at *oriC* (6.3%). A quadratic term improves the model
significantly over linear (LR χ² = 13.23, df = 1, p = 2.8 × 10⁻⁴); cubic does
not improve on quadratic (p = 0.053). Pure gene dosage predicts a maximum **at**
the origin. The observed peak sits where the ribosomal protein and RNA
polymerase cluster lies, so operon organisation is at least as plausible an
explanation as dosage, and this design cannot separate the two.

The replichores also differ by ~2.7× in slope (β = −0.759 clockwise vs −2.041
counter-clockwise), which is worth investigating rather than averaging away.

Pseudo R² of 0.025 means position explains little of the variance in
essentiality. The gradient is statistically unambiguous and biologically modest.

## Validation before modelling

*oriC* is **parsed from the annotation's `rep_origin` feature**, never
hardcoded — an earlier draft of this work used a remembered coordinate that
turned out to belong to a different sequence version.

Cumulative GC skew gives an independent, sequence-only estimate of the origin:

```
annotated oriC midpoint  3,925,859
GC-skew origin estimate  3,925,000   (859 bp discrepancy — PASS)
published dif site       1,588,774
GC-skew terminus est.    1,545,000   (43,774 bp — expected; ter is a broad region)
```

Two independent methods agreeing to within 1 kb means the coordinate handling
is sound. `gc_skew.py` exits non-zero if they ever disagree by more than 20 kb.

## Data

**Essentiality — PEC** (Profiling of *E. coli* Chromosome).
`https://shigen.nig.ac.jp/ecoli/pec/download/files/PECData.dat`
Chosen over the Keio and TraDIS datasets for one decisive reason: **PEC is built
on MG1655**, the same strain as our genome, while Keio and TraDIS use BW25113.
That removes a cross-strain mapping step and its silent failure modes.

PEC states no licence or reuse terms. Cite Hashimoto et al. (2005) and
Kato & Hashimoto (2007); contact shigen@nig.ac.jp before publishing from it.

**Genome — RefSeq** `GCF_000005845.2` / `NC_000913.3` (4,641,652 bp).
Original sequence: Blattner et al., *Science* 277:1453 (1997).

**Coordinate hazard.** PEC's coordinates are U00096.2; ours are U00096.3. The
join is on **b-number only**, and every coordinate comes from our own
annotation. `build_dataset.py` discards PEC's `Start`/`End` columns outright.

## Numbers that should reconcile

| Quantity | Value |
|---|---|
| Protein-coding genes (pseudogenes excluded) | 4,290 |
| PEC protein-coding rows with a b-number | 4,303 |
| Joined | 4,124 (96.1%) |
| Usable essential/nonessential calls | 4,121 |
| Essential | 286 (6.9%) |

PEC's website reports 302 essential genes; we count 286. The difference is
expected — our count covers only protein-coding genes carrying a b-number that
also match the RefSeq annotation. The 166 unmatched genes are not yet
characterised and are a known loose end.

## Running it

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt

# Download inputs into data/raw/ (see "Data" above), then:
.\.venv\Scripts\python.exe -I src\build_dataset.py   # join -> data/processed/genes.csv
.\.venv\Scripts\python.exe -I src\gc_skew.py         # validation, fails loudly
.\.venv\Scripts\python.exe -I src\analyze.py         # model + controls + figure
```

`data/raw/` and `.venv/` are git-ignored; both are reproducible from pinned
accessions and `requirements.txt`.

## Outputs

- `results/gc_skew.png`, `results/gc_skew.txt` — origin validation
- `results/hd2_essentiality_vs_distance.png` — binned rates with Wilson CIs, fitted curve
- `results/hd2_model.txt` — full model, all three controls, shape test
- `data/processed/provenance.txt` — accession, *oriC*, join counts

## Limitations

1. **Association, not mechanism.** Dosage, operon organisation and expression
   level are confounded along the chromosome. This design separates none of them.
2. **One strain, one condition.** PEC essentiality reflects rich medium at 37 °C.
   Essentiality is condition-dependent.
3. **Not independently replicated.** Goodall et al. (2018) TraDIS (CC BY 4.0,
   strain BW25113, 358 essential genes) is the obvious replication and has not
   been run here.
4. **The curve is unexplained.** Locating the 0.2–0.4 peak and the replichore
   asymmetry is the real next question, and more interesting than H-D2 was.
