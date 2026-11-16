# RT-qPCR primer designer

Designs gene-specific **RT primers** and **qPCR primer pairs** from mRNA FASTA
files, checks them for secondary structure, dimers and specificity (local BLAST
in-silico PCR), and writes ranked options to an xlsx workbook, TSV tables and an
HTML QC report.

```
targets/<TARGET>/<name>.fasta  ──►  <YYYYMMDD>_primer_outputs/
                                      primer_designs.xlsx   all tables, one sheet each
                                      summary.tsv ...       the same tables as TSV
                                      QC_report.html        maps, QC plots, specificity
                                      run.log, config_used.yaml
```

The pipeline only reads `targets/`. New targets are added with
`fetch_targets` (see [Adding targets](#adding-targets)) or by hand.

## Setup (once)

```bash
conda env create -f environment.yml
conda activate rtqpcr-primers
```

NCBI BLAST+ (`blastn`, `blastdbcmd`) is not in the environment, because bioconda
has no Windows build. Install it from NCBI. It is found on PATH or in
`C:\Program Files\NCBI\blast-*\bin` and `C:\Program Files\ncbi-blast-*\bin`.
Alternatively, set `blast.bin_dir` in the config.

The local database `databases/blast/human` combines GRCh38 with the RefSeq human
transcriptome. `databases/blast/blast_manifest.json` records its sources and
checksums. To rebuild it:

```bash
python ../barcode_designer/scripts/build_blast_db.py --db-dir databases/blast
```

## Adding targets

To fetch a gene's major transcript from NCBI by its gene symbol:

```bash
python -m rtqpcr_designer.fetch_targets TGFBR2 SMARCAL1
```

The transcript is chosen by rule, never by guesswork:

1. `--accession GENE=NM_...` if given;
2. otherwise the **MANE Select** transcript, the single representative
   transcript per human protein-coding gene that NCBI and Ensembl agree on;
3. otherwise the **RefSeq Select** transcript.

A gene with neither is skipped, and its RefSeq transcripts are listed so you can
pick one with `--accession`. Each gene gets `targets/<GENE>_<accession>/` with:

- `<GENE>.fasta`: NCBI's FASTA, byte for byte;
- `<GENE>.dna`: a SnapGene file with the GenBank annotation (CDS, exons, signal
  peptide, sites, polyA);
- `source.json`: the accession, the selection rule, the gene's other transcripts,
  the retrieval date and the NCBI URLs.

The script also checks that the accession and version are in the local BLAST
database. If they are not, the specificity screen would report
`TARGET_NOT_DETECTED`. At the end it prints the folder names to add to the
config.

Options:

- `--list`: show the transcripts and the choice without writing anything.
- `--force`: overwrite an existing folder whose FASTA differs. This also replaces
  its `.dna` file and any primers annotated in it.
- `--taxon`: another species (default 9606, human).
- `--no-db-check`: skip the BLAST database check.

Set `NCBI_API_KEY` to raise NCBI's rate limit. Sources: NCBI Datasets v2 (gene
product report, which carries the MANE/RefSeq Select flag) and E-utilities
efetch.

MANE Select is a sensible default but not always the isoform you want. VEGFA's
MANE Select is NM_003376 (variant 2), whereas the hand-picked
`VEGFA_NM_001025366` is variant 1. If you need several isoforms, check that the
amplicon lies in exons all of them share: the `isoforms_amplified` column lists
which transcripts each pair detects.

## Running

1. Put each target's **mRNA** sequence (e.g. the RefSeq `NM_` record) in its own
   folder under `targets/`, with one FASTA per folder (`fetch_targets` does this).
2. Edit `config/config.yaml` (or a copy of it) and list the folder names under
   `rt_targets` and/or `qpcr_targets`.
3. Run:

```bash
conda activate rtqpcr-primers
python -m rtqpcr_designer --config config/config.yaml
```

Options: `--no-blast` (skip the specificity screen), `--no-report`,
`--outdir DIR`, `-v`.

Run time for the six example targets is about 7 minutes on a cold cache. Most
of that is the first BLAST round over about 200 oligos. Re-runs take about 1.5
minutes, because exon maps and BLAST sites are cached in `cache/`. Targets are
designed in parallel (`run.threads` processes). Each run gets a new dated folder. A second run on the same
day becomes `..._primer_outputs_2`, so earlier results are never overwritten.

### Evaluating existing primers

To judge primers you already have, such as hand-designed or published ones,
with the same code and criteria:

```bash
python -m rtqpcr_designer.evaluate --primers path/to/primers.csv --designs 20261027_primer_outputs
```

The CSV needs a name, target gene, sequence and role column; the lab's
`primers_database.csv` format works as is. Each primer is located on its
target mRNA and checked for:

- primer3 constraints, structure and pair/set geometry;
- exon-junction and CDS placement;
- BLAST in-silico PCR and the pooled-RT cross-check.

With `--designs`, each set is also compared with the pipeline's options for
that target. Output: `<YYYYMMDD>_primer_evaluation/` next to the CSV, with
`primer_evaluation.xlsx` and TSVs (verdict, oligo_checks,
specificity_products, pool_crosscheck).

To re-render the report after editing `report/report.Rmd`:
`Rscript report/render_report.R <output folder>`.

## What gets designed

| target listed in | design |
|---|---|
| `rt_targets` and `qpcr_targets` | **linked sets**: RT primer + qPCR fw/rv inside the cDNA it primes |
| `qpcr_targets` only | qPCR fw/rv pairs |
| `rt_targets` only | RT primers |

Geometry of a linked set, on mRNA coordinates:

```
5' ────────────[fw>]══ amplicon ══[<rv]──── gap ────[<RT]──────── 3'
   <──────────────────── cDNA (≥ cdna_min_length) ─────┘
```

- The RT primer's 5' end lies at least `cdna_min_length` (400) nt from the
  transcript 5' end.
- The qPCR reverse primer ends `rt_gap` (20–300) nt upstream of the RT primer.
- The amplicon is `amplicon.min`–`amplicon.max` (80–150) bp.

`run.n_options` options are delivered per target. Options share no oligo, and
their amplicons (or RT sites, for RT-only designs) start at least
`min_option_offset` nt apart, so each option is a real alternative and not a
1-nt shift of the previous one.

### Primer windows

All qPCR primers in a run share one thermal program, so they share one tight
window: 18–24 nt, Tm 59–61 °C, at most 1 °C between the two primers of a pair.
RT primers are 25–32 nt at Tm 62–68 °C. That matches the lab's existing RT
primers: dg049, dg052 and dg058 measure 63–65 °C under these conditions, while
the GC-rich HRAS dg046 measures 73 °C. The window also suits 50–60 °C RT
enzymes.

Tm is primer3's SantaLucia nearest-neighbour value at 50 mM Na⁺, 1.5 mM Mg²⁺,
0.6 mM dNTP and 50 nM oligo, i.e. Primer-BLAST's defaults. Set
`conditions` to your master mix if you prefer absolute values. SnapGene
reports different Tms for the same oligos, so compare like with like.

### Exon junctions and CDS

The FASTA carries no annotation, so both are derived:

- **Exons**: the mRNA is aligned to the GRCh38 database (its own locus at ≥97%
  identity, which excludes processed pseudogenes such as KRASP1). The aligned
  blocks are the exons, and each junction is placed on the GT–AG splice site.
  Where a junction cannot be placed exactly, the whole range of possible
  positions is kept, and a primer only counts as spanning it if it does so
  everywhere in that range. Results are cached in `cache/`.
- **CDS**: the longest ORF, which equals the RefSeq CDS for every current
  target. Override it per target with `targets: {NAME: {cds: [start, end]}}`.

A pair counts as gDNA-protected (tier 0) if a primer spans a junction (≥5 nt
past it at the 3' end, ≥7 at the 5' end) or if the amplicon flanks an intron
long enough that the genomic product exceeds `gdna_max_product` (1 kb). A pair
that flanks a shorter intron is tier 1; one with no junction is tier 2.
Single-exon targets still get primers. Their junction column says so, and a
no-RT control is essential for them.

### Ranking

`design.ranking: [cds, exon_junction, warnings, penalty]`. Earlier criteria win
outright:

1. amplicon inside the CDS, then at the CDS boundary, then in a UTR;
2. junction tier (above);
3. fewer QC warnings;
4. primer3 penalty plus the pair Tm difference.

## QC

Hard filters (candidate removed): primer3's constraints (size, Tm, GC, poly-X
>4, >3 G/C in the last five bases, 3'-end stability) and any hairpin or dimer
whose structure melts at or above 47 °C.

Warnings (kept, ranked lower, listed in `warnings`):

| code | meaning |
|---|---|
| `HAIRPIN`, `SELF_DIMER`, `SELF_DIMER_3P` | single-oligo structure ΔG (37 °C) below `qc` thresholds |
| `PAIR_DIMER(_3P)` | fw × rv dimer; `_3P` means it pairs a 3' end and can extend |
| `RT_QPCR_DIMER(_3P)` | RT primer × qPCR primer (the RT primer is carried into the qPCR with the cDNA) |
| `G_RUN`, `DINUC_REPEAT` | GGGG+ or a ≥4× dinucleotide repeat inside a primer |
| `AMPLICON_GC` | amplicon GC outside 35–65% |
| `PQS_AMPLICON` | G-quadruplex motif on either strand of the amplicon (PCR stalling) |
| `PQS_RT_PATH` | RNA G4 motif between the amplicon start and the RT primer, which the RT must read through |
| `PQS_AT_SITE` | RNA G4 motif at the RT primer binding site |
| `GDNA_PRODUCT` | in-silico PCR amplifies the gene's own genomic locus (gDNA contamination would be detected) |
| `ISOFORM_SIZE` | another isoform of the gene gives a different-size product (extra melt peak) |
| `TARGET_NOT_DETECTED` / `RT_TARGET_NOT_DETECTED` | the input accession was not hit; usually a version mismatch with the database |
| `RT_OFFTARGET_SITES` | the RT primer can prime on other genes' transcripts |
| `POOL_DIMER` | conflicts with another target's recommended oligos (pooled RT) |
| `WEAK_OFFTARGET` | an off-target product from sites with 3 mismatches (weak priming) |
| `OFFTARGET_PRODUCT` | **fail**: an off-target product (another gene's transcript or another genomic locus) from sites with ≤2 mismatches |

## Specificity screen

Every oligo is BLASTed (`blastn-short`, no masking) against the genome +
transcriptome. A hit counts as a **primable site** if it has ≤1 mismatch in the
primer's last 5 bases and few mismatches overall, counted over the whole primer
and not just the aligned part. Any two facing primable sites within 2 kb form
a product, from any primer combination (fw+rv, fw+fw, rv+rv).

"Few" is calibrated to chance. A 20-mer has about 1,800 genomic sites with ≤4
mismatches, about 160 with ≤3, and about 10 with ≤2. Primer-BLAST's ≤4-mismatch
rule would therefore make nearly every pair "amplify" a random locus somewhere
in 3 Gb. The first test run confirmed this: most sets failed on noise. Two tiers
replace it:

- **≤2 mismatches** (`fail_max_mismatches`): an off-target product **fails** the
  set. The chance level is about 1e-4 per pair, so what is found is real: a
  paralogue, a pseudogene or a repeat.
- **≤3 mismatches** (`warn_max_mismatches`): the product is reported and flagged
  `WEAK_OFFTARGET`. About 5% of sets get one by chance.

Products are classed as:

- **target**: the input accession.
- **isoform**: another transcript of the same gene. Allowed, and listed in
  `isoforms_amplified`.
- **gdna_target**: the gene's own locus. Allowed, and flagged `GDNA_PRODUCT`.
- **off_target_tx / off_target_gdna**: anything else. The set fails or warns,
  depending on the tier.

For linked sets, `isoforms_detected_by_set` lists the isoforms where the RT
primer also sits downstream of the product, i.e. the transcripts the whole set
measures.

Options are screened lazily. The best diverse candidates are assumed to pass,
screened, and replaced by the next best if they fail, until `n_options` pass.
Results are cached per oligo in `cache/`, so re-runs and overlapping designs
skip the search.

**Sensitivity**: BLAST only reports a site that shares an exact
`blast.word_size`-nt stretch (default 11) with the primer. A site with three or
more evenly spread mismatches can therefore be missed. Such sites prime poorly,
but `word_size: 7` (Primer-BLAST's setting) closes the gap at roughly ten
times the run time (~10 min per 100 primers locally, versus about a minute).

## Pooled RT

All RT primers of a run are assumed to go into one RT reaction. Every RT primer
is checked against every other (under RT conditions), and every qPCR primer
against the RT primers it will meet as carry-over (under qPCR conditions). The
`Recommended_order` sheet holds one option per target, chosen so that no pair
of recommended oligos conflicts. The targets with the fewest options choose
first. The `Pool_crosscheck` sheet lists every pairing.

## Output tables

| sheet / TSV | contents |
|---|---|
| `Summary` | one row per option: sequences 5'→3', positions, Tm, GC, amplicon, junction, cDNA length, specificity, warnings |
| `Recommended_order` | the recommended oligo per role and target, ready to order |
| `Oligos` | one row per oligo with full thermodynamic QC |
| `Specificity_products` | every in-silico PCR product of every option |
| `Pool_crosscheck` | cross-target dimer checks |
| `Targets`, `Exons` | per-target annotation: CDS, exon map, junction signals, intron sizes, alternative loci |
| `Design_log` | candidate counts per stage and primer3's rejection statistics |
| `Parameters` | every effective setting, including defaults |

## Tests

```bash
python -m pytest -q tests
```
