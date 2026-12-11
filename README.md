# Hidden Nucleotide-Level Evolutionary Constraints

Searching for regions of reduced synonymous variation in influenza A (H3N2)
coding sequences, and testing whether they coincide with previously described
functional RNA elements.

**Authors:** Matej Milicic (a11727290), Nikola Yordanov (a11923910)
**Supervisor:** Alexander Pfundner
**Institution:** University of Vienna

---

## Biological questions

1. Which regions within selected influenza coding sequences show **reduced
   synonymous variation** relative to an appropriate background?
2. Is this pattern consistent with **additional nucleotide-level constraints**
   beyond protein coding?
3. Do these regions **coincide with previously described functional features**,
   such as RNA packaging signals?

### Rationale

Synonymous substitutions do not change the encoded protein and are therefore
usually treated as approximately neutral. Influenza segments, however, must do
two jobs with the same sequence: encode a protein *and* carry the structured RNA
signals required for correct packaging of all eight segments. Where those
signals overlap a coding region, they constrain the RNA invisibly at the protein
level. Windows of unexpectedly low synonymous variation are therefore a candidate
signature of such hidden constraint.

---

## Status

| # | Milestone | Status |
|---|-----------|--------|
| 1 | Curated dataset | **done** |
| 2 | Codon-aware alignments | **done** |
| 3 | Constraint analysis | not started |
| 4 | Delivery | not started |

No candidate regions have been identified yet. Everything below establishes that
the data are clean, that alignment coordinates are consistent, and that enough
synonymous variation exists for the question to be answerable.

The dataset was rebuilt from scratch in December 2026 after a filter had been
omitted in the first download (see *Dataset history*). All figures in this
document refer to the current dataset.

---

## Data

All sequences come from a single public source, so the dataset can be rebuilt
from the accession lists in `data/raw/`.

**Source:** [NCBI Virus](https://www.ncbi.nlm.nih.gov/virus/vssi/#/)

**Query parameters** (one query per segment):

| Field | Value |
|---|---|
| Virus / Taxonomy | Influenza A virus |
| Sequence database | GenBank |
| Ambiguous characters | 0 |
| Genotype | H3N2 |
| Host | human |
| Collection date | 2023-01-01 to 2025-12-31 |
| Segment | 4 (HA), 5 (NP), 6 (NA) |

**Downloads per segment:** Coding Region FASTA (`cds.fasta`), Results Table CSV
(`metadata.csv`, all fields, with version), Nucleotide accession list
(`accession.txt`, with version).

### Download pool

Records returned per segment, by collection year:

| Segment | Gene | Total | 2022 | 2023 | 2024 | 2025 |
|---|---|---|---|---|---|---|
| 4 | HA | 21,664 | 227 | 2,838 | 8,439 | 10,160 |
| 5 | NP | 20,954 | 226 | 2,641 | 8,245 | 9,842 |
| 6 | NA | 21,387 | 232 | 2,773 | 8,346 | 10,036 |

The 2022 records are returned despite the date filter and are discarded by the
curation script's own year filter, which reports them as `wrong_year`. Every
year from 2023 onwards offers far more than the 50 records the cap draws, so the
cap is the binding constraint in all nine groups.

### Final dataset

| Segment | Gene | Records | CDS length | Protein |
|---|---|---|---|---|
| 4 | HA (hemagglutinin) | 150 | 1698 nt | 566 aa |
| 5 | NP (nucleoprotein) | 150 | 1494 nt | 498 aa |
| 6 | NA (neuraminidase) | 150 | 1407 nt (149 records), 1401 nt (1 record) | 469 / 467 aa |

Lengths are after removal of the terminal stop codon. 50 records per year per
segment, three years, three segments — the cap is met exactly everywhere.

HA and NP are length-uniform, so their alignments contain no indels. One NA
record is two codons shorter than the rest; see *Alignment structure*.

### Reproducibility

The curation script draws its sample with a fixed random seed. The seed makes the
selection reproducible **for a given pool** — it does not make the pool
reproducible. NCBI keeps depositing records collected in 2023–2025, so the same
query run at a later date returns more sequences and the seed then selects a
different subset from them.

What makes the dataset reproducible is therefore the **accession list in
`data/raw/`**, not the seed. This was confirmed in practice: re-running the same
query in December 2026 returned a larger pool and a different sample (see
*Dataset history*).

---

## Repository structure

```
.
├── README.md
├── pipeline.sh                        milestone 2, whole chain, SLURM-ready
├── scripts/
│   ├── curate_dataset.py              milestone 1
│   └── variation_summary.py           descriptive statistics
├── data/
│   ├── raw/<SEG>/                     downloads from NCBI Virus, unmodified
│   │   ├── accession.txt
│   │   ├── cds.fasta
│   │   └── metadata.csv
│   └── processed/                     curated dataset (shared starting point)
└── <author>/                          one branch per author, different tools
    ├── data/processed/
    │   ├── <SEG>_cds.fasta            after QC, dedup and per-year cap
    │   ├── <SEG>_cds_u.fasta          Unix line endings, "_" instead of "|"
    │   └── <SEG>_cds_nostop.fasta     terminal stop codon removed
    ├── proteins/<SEG>_prot.fasta
    ├── alignments/
    │   ├── <SEG>_prot_aln.afa         protein alignment
    │   └── <SEG>_codon_aln.fasta      codon alignment
    └── logs/
```

The alignment and back-translation steps are deliberately done with **different
tools** by each author so that the results can be compared:

| Step | Matej | Nikola |
|---|---|---|
| Protein alignment | MUSCLE 5.3 | MAFFT |
| Back-translation | trimAl 1.5.1 | PAL2NAL |

`pipeline.sh` selects the branch through the `BRANCH` variable, which defaults to
`matej`. Running `BRANCH=nikola sbatch pipeline.sh` processes the other branch
with the same code.

---

## Workflow

### Milestone 1 — Curated dataset

`scripts/curate_dataset.py`. Per segment:

- build one metadata table (accession, isolate, segment, collection year)
- keep collection years 2023–2025 only
- require a CDS to be present for the accession
- require the record to be in the VADR pass list
- structural CDS check: length divisible by 3, **alphabet restricted to ACGT**,
  starts with `ATG`, ends in a stop codon, no internal stop codon
- collapse records with byte-identical CDS
- cap at 50 records per year per segment, selected with a fixed random seed

Output: `data/processed/<SEG>_cds.fasta`, `metadata_final.tsv`.

The alphabet check is a local safeguard that does not rely on the NCBI query
having been set up correctly. It is the check that would have caught the two
artefact records of the first dataset at curation time rather than at alignment
time.

The isolate column is looked up rather than assumed: NCBI Virus names it
differently depending on which columns are selected for the export. The current
download calls it `Isolate_Strain`; the previous one called it `Isolate`.

### Milestone 2 — Codon-aware alignments

The whole chain is implemented in `pipeline.sh`, which runs the six steps below
and exits non-zero if any validation check fails.

```bash
bash pipeline.sh              # run on the login node, about a minute
sbatch pipeline.sh            # submit to SLURM
bash pipeline.sh --skip-align # rerun only the preparation steps
```

#### 1. Normalise the CDS

Two problems have to be fixed first. Both are silent: nothing fails, the results
are simply wrong.

**Record IDs contain `|`.** EMBOSS splits sequence names at `|`, which breaks the
CDS ↔ protein ID correspondence that back-translation depends on. In practice
transeq hung on the first record until the character was replaced.

**The files carry CRLF line endings** (created on Windows). EMBOSS strips `\r` on
read, but `awk` does not, so sequence-level editing is off by one character per
line. This first appeared as a stray `X` at the end of every protein: the stop
codon removal had cut `GA\r` instead of `TGA`, leaving 1699 nt, which is not
divisible by three.

```bash
sed 's/\r$//; s/|/_/g' <in> > <out>
```

#### 2. Remove the terminal stop codon

`*` is not an amino acid and is not handled consistently by protein aligners. It
is removed from the CDS rather than trimmed from the protein afterwards, so that
`len(CDS) == 3 * len(protein)` continues to hold — back-translation depends on
that relation.

#### 3. Translate (EMBOSS transeq)

```bash
transeq -sequence <nostop.fasta> -outseq <prot.fasta> -frame 1
sed -i '/^>/ s/_1$//' <prot.fasta>      # transeq appends the frame number
```

#### 4. Protein alignment (MUSCLE)

```bash
muscle -align <prot.fasta> -output <prot_aln.afa> -threads ${SLURM_CPUS_PER_TASK}
```

MUSCLE 5 syntax differs from version 3 — it is `-align`/`-output`, not
`-in`/`-out`.

#### 5. Back-translation (trimAl)

```bash
trimal -in <prot_aln.afa> -backtrans <nostop.fasta> -out <codon_aln.fasta>
```

No trimming is applied. The point of the step is to project the protein alignment
back onto nucleotides so that alignment columns correspond to codon positions.

#### 6. Validation

Seven checks per segment. The job fails if any of them fails, so a `COMPLETED`
SLURM job is itself the statement that the alignments are sound.

- CDS and protein IDs identical and in the same order
- no leftover `_1` frame suffix in protein IDs
- no stop codons remaining in the protein
- `len(CDS) == 3 × len(protein)`
- codon alignment width is exactly three times the protein alignment width
- back-translation reproduces the input CDS exactly, after removing gaps
- gap count reported per segment

| Check | HA | NP | NA |
|---|---|---|---|
| Records | 150 | 150 | 150 |
| Protein alignment length | 566 | 498 | 469 |
| Codon alignment length | 1698 | 1494 | 1407 |
| Gaps | 0 | 0 | **6** |
| CDS ↔ protein IDs identical and in order | ✓ | ✓ | ✓ |
| `len(CDS) == 3 × len(protein)` | ✓ | ✓ | ✓ |
| Back-translation identical to input CDS | ✓ | ✓ | ✓ |

Run of 9 December 2026, SLURM job 8450202, partition `xeon_0384`, 16 CPUs,
16 GB. Runtime for all three segments: **30 s** (HA 17 s, NP 3 s, NA 8 s).

### Milestone 3 — Constraint analysis

Not started. Open methodological questions are listed under *Known limitations*.

### Milestone 4 — Delivery

Not started.

---

## Results so far

### Alignment structure

**HA and NP are gap-free.** Every sequence within these segments has identical
length, so H3N2 HA and NP contain no indels across 2023–2025. Each alignment
column corresponds to a fixed codon position in all 150 sequences, and positions
are directly comparable between years without any coordinate mapping.

**NA contains one indel.** A single record is two codons (6 nt) shorter than the
other 149, which the alignment represents as 6 gap characters. The NA protein is
anchored to the membrane by a stalk region that tolerates length variation, and
stalk deletions are a well-described feature of circulating influenza strains.
This is biological variation, not a data defect: the record passes every
structural check, and the back-translation reproduces it exactly.

For milestone 3 this means NA alignment columns still map to a single coordinate
system, but one record carries gaps at two of them. Window statistics on NA must
treat gap positions as missing data rather than as observed identity.

### Variation per gene

Computed on the curated dataset, all years pooled, with `scripts/variation_summary.py`.

| Gene | Records | Unique proteins | Synonymous-only duplicates | Codons | Variable aa sites | Synonymous-only codons | Variable fourfold sites |
|---|---|---|---|---|---|---|---|
| HA | 150 | 128 | 22 | 566 | 141 (25 %) | 193 | 76/147 (52 %) |
| NP | 150 | **53** | **97** | 498 | 53 (11 %) | 201 | 86/177 (49 %) |
| NA | 150 | 108 | 42 | 469 | 100 (21 %) | 161 | 79/158 (50 %) |

*Synonymous-only codons* vary while the encoded amino acid does not. *Fourfold
sites* are codon positions at which all four bases encode the same amino acid, so
every change there is synonymous by construction — the cleanest available proxy
for how much synonymous change a gene is free to accumulate. All CDS are distinct
at the nucleotide level, so records sharing a protein differ **only** at
synonymous positions.

The unique-protein counts agree exactly with MUSCLE's independent dereplication
(`Derep 128 uniques, 22 dupes` for HA, `53 / 97` for NP, `108 / 42` for NA). In
the previous dataset the two disagreed by one to four sequences, because records
containing ambiguous bases translate to `X` in the Python script while transeq
resolves an ambiguous codon whenever the amino acid is unambiguous (`AAR` → Lys).
With ambiguous records now excluded at curation time, the discrepancy disappears
— a useful cross-check that the two code paths see the same dataset.

### Interpretation

**Protein conservation and nucleotide conservation are decoupled.** NP is by far
the most conserved gene at the protein level (11 % variable amino-acid sites,
against 21–25 % for HA and NA, which are under antigenic selection) yet carries
the largest number of purely synonymous variable codons. In NP, 150 distinct RNA
sequences encode only 53 distinct proteins: roughly two thirds of the dataset
differs from another record exclusively at positions that do not change the
protein.

**There is enough synonymous variation to work with.** In all three genes about
half of the fourfold-degenerate sites are variable. This is the answer to
milestone 2's question: a usable background exists against which unusually
conserved windows could stand out. Had a gene shown only a few percent, the
project's question could not have been addressed there.

This decoupling is what makes the hypothesis testable. If a region of NP turns
out to be conserved at synonymous sites as well, that conservation cannot be
explained by protein-level selection, because the protein is already nearly
invariant genome-wide.

**The conclusions are stable across samples.** The first dataset was a different
random draw of 149–150 sequences from a smaller pool, and produced the same
picture: NP most conserved at the protein level, most synonymous variation, far
fewer distinct proteins than records, and roughly half of fourfold sites variable
in every gene.

| | var aa | syn-only codons | fourfold variable | unique proteins |
|---|---|---|---|---|
| HA — first dataset (149) | 130 (23 %) | 201 | 76/153 (50 %) | 125 |
| HA — current (150) | 141 (25 %) | 193 | 76/147 (52 %) | 128 |
| NP — first dataset (149) | 42 (8 %) | 207 | 96/185 (52 %) | 50 |
| NP — current (150) | 53 (11 %) | 201 | 86/177 (49 %) | 53 |
| NA — first dataset (150) | 112 (24 %) | 177 | 87/148 (59 %) | 120 |
| NA — current (150) | 100 (21 %) | 161 | 79/158 (50 %) | 108 |

The differences are sampling variation between two draws from the same
population. That the ordering and the interpretation survive the resampling is
evidence that they are not artefacts of one particular subset.

---

## Dataset history

The dataset was downloaded twice. The second download is the one in use; the
first is documented here because it shaped the curation code.

**First download (November 2026).** The NCBI *Ambiguous Characters = 0* filter
was not applied — the field was left unset in the query form. Two records with
ambiguous bases therefore entered the dataset and passed every automated check,
because the checks at the time did not inspect the sequence alphabet. Both were
found manually during alignment:

- **`PX751247.1` (HA)** — 740 `N`, affecting 250 of 567 codons (44 % of the
  protein). Translation produced 250 `X`.
- **`PQ578511.1` (NP)** — 1500 nt where every other NP record was 1497 nt. The
  three extra characters were a contiguous `NNN` at positions 865–867; after
  removing them the sequence was 99.87 % identical to the other NP sequences. The
  apparent insertion was a sequencing gap padded with `N`.

Both were excluded by accession, which left 149 records in HA and NP and broke
the 50-per-year cap for one year in each.

**Second download (December 2026).** The query was repeated with *Ambiguous
Characters = 0* set. In parallel, `curate_dataset.py` was extended with a local
alphabet check (`set(sequence) - set("ACGT")`), so that the dataset no longer
depends on the query form having been filled in correctly. The exclusion-by-
accession workaround is no longer needed and the cap is met exactly: 150 records
per segment.

An earlier version of this README stated that the NCBI filter had failed to
exclude the two records. That was wrong — the filter had never been set.

---

## Known limitations

**NA is not length-uniform.** One record carries a two-codon deletion. Any
per-window statistic on NA must treat the corresponding gap positions as missing
data. HA and NP are unaffected.

**The curation sample depends on the download date.** The random seed fixes the
selection only for a given pool, and the pool grows as records are deposited. The
accession lists in `data/raw/` are the authoritative record of which sequences
the results refer to.

**`/lisc/data/scratch/` is not backed up.** All analysis code lives in this
repository; the cluster directory holds working copies and intermediate files
only.

**Open questions for milestone 3:**

- *What is an appropriate background?* A window is only "low" relative to
  comparable regions, and that comparison set still has to be defined.
- *Codon degeneracy.* Twofold-degenerate sites can vary synonymously in fewer
  ways than fourfold sites and therefore show less synonymous variation by
  construction. This must be accounted for before calling a site conserved.
- *Shared ancestry and sampling.* Sequences are related through a phylogeny and
  are not independent observations. H3N2 in particular undergoes recurrent
  selective sweeps, so within-year diversity is depressed genome-wide and not
  only at constrained sites.
- *Binary variation is not diversity.* The counts above record whether a site
  varies at all. Most variable sites are singletons, so nucleotide diversity π
  will be needed to distinguish a site that varies in one sequence from one that
  varies in half of them.

---

## Environment

Analyses run on the [LiSC cluster](https://lisc.univie.ac.at) of the University
of Vienna, project directory `/lisc/data/scratch/cube/hidden_evoconst`.

| Tool | Module |
|---|---|
| EMBOSS (transeq) | `EMBOSS/6.6.0-foss-2025a` |
| MUSCLE | `MUSCLE/5.3` |
| trimAl | `trimAl/1.5.1-GCCcore-13.3.0` |
| Python | 3 |

`pipeline.sh` carries its own `#SBATCH` header (partition `xeon_0384`, 16 CPUs,
16 GB, 4 h limit) and can be submitted directly with `sbatch`. It is short enough
to run on a login node as well.

---

## Project log

| Week | Who | What |
|---|---|---|
| 12–18 Oct | Nikola | Git repository set up |
| 19–25 Oct | Nikola, Matej | Curated dataset (milestone 1) |
| 24–26 Nov | Matej | Translation, protein alignment (MUSCLE), back-translation (trimAl), validation; two artefact records identified and excluded |
| 7 Dec | Matej | Whole milestone-2 chain consolidated into `pipeline.sh` with built-in validation; `variation_summary.py` written |
| 7–9 Dec | Matej | Dataset re-downloaded with *Ambiguous Characters = 0* applied; alphabet check added to the curation script; pipeline re-run; descriptive statistics recomputed |

### Engineering note

The validation step of `pipeline.sh` originally compared the codon alignment to
the input CDS character by character. That comparison is only correct for a
gap-free alignment, which the first dataset happened to be. The NA deletion in
the current dataset made it fail on a correct alignment. Gaps are now stripped
before the comparison:

```bash
diff <(awk "$FASTA_LINEARISE" "$cds"  | sort) \
     <(awk "$FASTA_LINEARISE" "$caln" | tr -d '-' | sort)
```

---

## Literature

- Beniston et al. (2024). *Locations and structures of influenza A virus
  packaging-associated signals and other functional elements via an in silico
  pipeline for predicting constrained features in RNA viruses.* PLoS
  Computational Biology.
  [doi:10.1371/journal.pcbi.1012009](https://doi.org/10.1371/journal.pcbi.1012009)
- Hu et al. (2026). *Disruption of the local vRNA structure at the end of HA
  encoding region interferes with the selective packaging of influenza A virus
  genome.* BBRC.
  [doi:10.1016/j.bbrc.2025.153082](https://doi.org/10.1016/j.bbrc.2025.153082)
