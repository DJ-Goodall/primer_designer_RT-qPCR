# Pre-mRNA primer designer

Designs RT + qPCR primer sets that detect **unspliced pre-mRNA**. It is the
companion of `rtqpcr_designer` (see the main [README](../README.md)), which
designs primers for **mature mRNA**.

| | mature mRNA | pre-mRNA |
|---|---|---|
| command | `python -m rtqpcr_designer` | `python -m premrna_designer` |
| config | `config/config.yaml` | `config/premrna_config.yaml` |
| output folder | `<date>_primer_outputs` | `<date>_premRNA_primer_outputs` |
| oligo names | `MYC_set1_qPCR_fw` | `MYC_premRNA_set1_qPCR_fw` |
| cache | `cache/` | `cache/premrna/` |
| reads out | steady-state mRNA (transcription and decay) | recent transcription |

Both read the same `targets/` folders. This package imports the other one's
thermodynamics, structure checks, pairing, BLAST screen and pool check, and
inherits its default windows and thresholds, so a primer is judged identically
in both. It never writes to the other pipeline's outputs or cache.

## Running

```bash
conda activate rtqpcr-primers
python -m premrna_designer --config config/premrna_config.yaml
```

For new genes, fetch the transcript with `python -m
rtqpcr_designer.fetch_targets GENE`, then list the folder name under
`premrna_targets` in a copy of the config. Setup and BLAST databases are those
of the main README.

## The assay

```
5' ==== exon n ====|---------------- intron n ----------------
           [fw>]  amplicon  [<rv] ---- gap ---- [<RT]
```

- The **forward primer** is in the exon; the **reverse** and **RT primers** are
  in the intron after it. Mature mRNA lacks two of the three sites.
- An excised intron lacks the forward site, so it is not detected either. The
  signal is RNA that has not yet been cut at that splice donor.
- **Introns are used in order from the 5' end.** Early introns report a change
  in transcription soonest. A later intron is used only when earlier ones do not
  fill the requested number of options. `introns: [2]` under `targets` forces one.
- **Intronic fallback.** A gene with no passing boundary set gets sets that lie
  wholly inside an intron. These are labelled `intronic`; they ignore mature
  mRNA but can also detect excised introns.
- Amplicon size, RT gap, primer Tm, size and GC, and minimum cDNA length are
  those of the mature pipeline. The cDNA length is counted as if the upstream
  introns were already spliced out, which is the shortest case.

Positions are on the pre-mRNA (genomic sequence from the first to the last exon
base), so a position is also the distance transcribed from the start.

## Specificity

The same in-silico PCR as the mature pipeline, with the verdict reversed:

- a product on any **spliced RefSeq transcript of the gene fails** the set;
- a product on any other gene or locus fails it, as before;
- the product at the gene's own genomic locus is the **target**.

Before design, two kinds of intron base are closed to primers: repeats (at
least `repeat_min_copies` genomic copies) and bases that some RefSeq transcript
retains.

Warnings are those of the main README, plus:

| code | meaning |
|---|---|
| `ISOFORM_COVERAGE(k/n)` | only k of the gene's n curated RefSeq transcripts contain the forward primer's exon; the others may start downstream and be missed |
| `EXTRA_LOCUS_PRODUCT` | a second product at the gene's own locus |
| `RT_BINDS_MATURE` | the RT primer also has a site in a spliced transcript of the gene |
| `RT_OFFTARGET_SITES` | here counts genomic sites too, because other genes' introns are only in the genome |

## Pooled RT

The RT primers are checked against each other **and against the mature sets in
`primer_database/primers_database.csv`**, so one RT reaction can serve both
assays. Those primers are already ordered, so a dimer with one of them counts as
a warning while candidates are ranked. The recommended set per gene is the best
one that fits the pool; any remaining conflict is listed as `POOL_DIMER`.

## At the bench

- **These primers amplify genomic DNA as efficiently as pre-mRNA.** DNase-treat
  the RNA and run a no-RT control for every sample.
- Pre-mRNA is scarce, so expect later Cq values than for the mature assay and
  check the standard curve at low input.
- Normalise to the existing mature reference genes.
- Primers are not checked for common SNPs, which are more frequent in introns
  than in exons.

## Output

`premRNA_primer_designs.xlsx`, the same tables as TSV, `premRNA_QC_report.html`,
`run.log` and `config_used.yaml`. The sheets match the mature pipeline's. The
summary adds the intron, genomic coordinates, distance transcribed, isoform
coverage, and the IDs of the gene's mature primer set.

## Tests

```bash
python -m pytest -q tests/test_premrna.py
```
