# TE-derived long non-coding RNAs associated with downy mildew resistance in foxtail millet

## Overview

This project reanalyses the published RNA-seq dataset from Han et al. 2026 (BMC Plant
Biology) to identify transposable element-derived long non-coding RNAs (TE-lncRNAs)
whose expression is genotype-dependent during downy mildew infection of foxtail
millet (*Setaria italica*).

The two genotypes are JG21 (susceptible) and rdm12 (resistant, an EMS mutant of
JG21). The pathogen is *Sclerospora graminicola*, the cause of foxtail millet downy
mildew.

**Tissue sampled: panicles (spikes) at the booting stage, not leaves.** Panicles were
collected at 12 h and 24 h after inoculation, with three biological replicates per
group. All references to the sampled tissue in this repository say panicle or spike.

## Why this framing

The published libraries are poly(A)-enriched. Poly(A) enrichment systematically
misses most direct transposable element transcripts, but it does capture
polyadenylated TE-lncRNAs. Framing the analysis as "TE-lncRNAs" instead of "TE
expression" matches the data and is defensible in peer review.

## Research question

Do susceptible JG21 and resistant rdm12 foxtail millet genotypes show differential
expression of TE-derived long non-coding RNAs in response to *S. graminicola*
infection at 12 h and 24 h post-inoculation?

## Hypotheses

- **H1.** A subset of lncRNAs identified in infected foxtail millet panicles contain
  TE-derived sequence (exonic TE overlap greater than 50% or fully TE-derived).
- **H2.** TE-lncRNAs show a genotype by treatment interaction: expression responses
  differ between JG21 and rdm12 after inoculation.
- **H3.** A subset of differentially expressed TE-lncRNAs lie in cis-proximity
  (less than 10 kb) to annotated defense-related genes.

## Scope caveats (stated in Methods)

- Captures polyadenylated TE-lncRNAs only. Non-polyadenylated TE transcripts are
  outside scope.
- Expression is measured at transcript level, not insertion dynamics. No claim of
  transposition is made.
- Association is not causation. Cis-proximity does not prove regulation.

## Dataset

Primary dataset: PRJNA1299158 (Han et al. 2026, BMC Plant Biology,
DOI 10.1186/s12870-026-08520-y).

| Field | Value |
| --- | --- |
| Design | 2 genotypes x 2 treatments x 2 timepoints x 3 reps = 24 libraries |
| Genotypes | JG21 (susceptible), rdm12 (resistant EMS mutant) |
| Tissue | Panicle (spike) at booting stage |
| Collection | 2022-09-15, Taigu, Shanxi, China |
| Library prep | VAHTS Universal V6 (poly(A), stranded) |
| Platform | Illumina NovaSeq 6000, PE150 |
| Reference genome | *S. italica* v2.2 (Phytozome / Ensembl Plants) |
| Sample sheet | `config/samples.csv` (24 rows) |

**Alias note:** the resistant cultivar is called "rdm12" in the paper. The BioSample
records list it as "M12". This repository uses rdm12 everywhere; the M12 alias is
recorded here so the mapping is never ambiguous.

Optional validation dataset: CRA008114 (36 libraries at GSA, China). Different
timepoints and genotypes, also poly(A). Day-7 decision gate: download one sample.
If it takes less than 2 h, do the full download. If it takes longer or fails, drop
validation; the primary dataset stands alone.

## Compute environment

- WSL2, 5 GB RAM cap, 8 cores, data in the Linux filesystem at `~/foxtail_te/`.
- Do NOT work in `/mnt/e/...`. Cross-filesystem I/O is 5-10x slower.
- All project data lives in the Linux filesystem, physically inside the WSL virtual
  disk (for example `E:\WSL\Ubuntu\ext4.vhdx`).
- Three mamba environments in `envs/`: `align`, `lnc`, `rstats`.

## How to run

Run the steps in order. R steps run separately from the shell driver.

```bash
# 0. References, HISAT2 index, TE annotation, Day-1 go/no-go checks
bash scripts/00_setup_refs.sh

# 1. Download raw reads (per-sample checkpointing; run under tmux)
bash scripts/01_download.sh

# 2. fastp QC + MultiQC
bash scripts/02_qc.sh

# 3. HISAT2 alignment + sort + index
bash scripts/03_align.sh

# 4. StringTie2 assembly, merge, gffcompare
bash scripts/04_assemble.sh

# 5. CPC2 + FEELnc lncRNA classification
bash scripts/05_lncrna.sh

# 6. TE overlap classification
bash scripts/06_te_overlap.sh

# 7. featureCounts count matrix
bash scripts/07_counts.sh

# 8. DESeq2 (R, run separately)
Rscript scripts/08_deseq2.R

# 9. Figures (R, run separately)
Rscript scripts/09_figures.R
```

Or run steps 00-07 with the master driver (it stops on first failure and logs
each step):

```bash
bash run_all.sh
```

Every script is idempotent: it skips outputs that already exist. Delete an output
file to re-run that step. Logs go to `logs/` under the project root.

## Day-by-day schedule

| Day | Deliverable |
| --- | --- |
| 1 | WSL on E:, environments, references, index built, pilot BAM + GTF |
| 2 | 12 h timepoint: 12 sorted BAMs |
| 3 | 24 h timepoint: 12 more BAMs, MultiQC across 24 |
| 4 | StringTie2, merge, CPC2, FEELnc, lncRNA GTF |
| 5 | TE overlap classification, featureCounts matrix |
| 6 | DESeq2 contrasts, Figures 1 and 3 |
| 7 | Validation decision + begin Methods and Results draft, Figure 2 |
| 8 | Interaction analysis, cis-proximity, enrichment, Figures 4-5 (+6 if validation) |
| 9 | Full manuscript draft, figures compiled, supplementary tables |
| 10 | Polish, bioRxiv preprint upload, BMC Plant Biology submission |

## Day-1 go/no-go gates

- HISAT2 index for *S. italica* v2.2 builds in less than 4 GB RAM under the WSL2
  5 GB cap.
- One pilot SRA sample downloads, trims, aligns, and produces a sorted BAM
  end to end.
- StringTie2 runs on the pilot BAM and emits a non-trivial GTF.

If any gate fails, stop and reassess. All three failing together probably means
hardware is the limit, and a lighter crop/pathogen system should be chosen
before day 2.

## Disk usage

| Stage | Change | Running total |
| --- | --- | --- |
| References + index | +5 GB | 5 GB |
| 24 raw fastq | +50 GB | 55 GB |
| 24 trimmed | +40 GB, delete 50 GB raw | 45 GB |
| 24 BAMs | +100 GB | 145 GB |
| Counts + DE + figures | +2 GB, delete 95 GB BAMs | 52 GB |
| Validation (optional) | +150 GB peak, stream and delete | under 200 GB |

**Rule: run `df -h ~/foxtail_te` at the end of every day. Below 100 GB free,
pause and clean.**

## Target journal

- Primary: BMC Plant Biology (same journal as Han et al. 2026; methods will
  match and reviewers will likely be sympathetic to a reanalysis angle).
- Backup: Frontiers in Plant Science.
- Others: Functional & Integrative Genomics; International Journal of Molecular
  Sciences.

Figures use a standardized theme (Arial 10 pt, no gridlines, thin axes) and are
exported at 300 DPI TIFF, 85 mm or 170 mm wide for BMC format.

## Repository layout

```
config/samples.csv        24-row sample sheet
envs/                     mamba environment files (align, lnc, rstats)
scripts/00_setup_refs.sh  references, HISAT2 index, TE annotation
scripts/01_download.sh    prefetch + fasterq-dump
scripts/02_qc.sh          fastp + MultiQC
scripts/03_align.sh       HISAT2 + samtools sort/index
scripts/04_assemble.sh    StringTie2 + merge + gffcompare
scripts/05_lncrna.sh      CPC2 + FEELnc
scripts/06_te_overlap.sh  bedtools TE overlap classification
scripts/07_counts.sh      featureCounts count matrix
scripts/08_deseq2.R       DESeq2 contrasts and interaction test
scripts/09_figures.R      Figures 1-5 (theme_pub + 300 DPI TIFF export)
scripts/kaggle/           Kaggle builders and helpers (build_kaggle.py, build_chunk1.py, download/upload, log fetch)
docs/methods_skeleton.md  Methods section skeleton
docs/SETUP.md             Setup notes
notebooks/colab/          Google Colab notebook + readme
notebooks/kaggle/         Kaggle notebooks (v4 full batch, chunk 1) + readme; archive/ holds the superseded v3
data/cpat/                CPAT hexamer table + trained model (.RData, local only)
runs/v4/                  v4 full-batch run record (status, progress, logs, signed URLs, run table)
runs/chunk1/              chunk 1 run record (monitor, run sheet, plan, status)
run_all.sh                master driver for steps 00-07
```
