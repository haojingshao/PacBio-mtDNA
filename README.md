# HiFi PacBio sequencing analysis scripts

Custom Python, R, Perl and shell scripts used to analyse PacBio HiFi reads for mismatch, insertion and deletion patterns.

These scripts accompany the sequencing data deposited in GEO/SRA. They are **not** a general-purpose variant caller. The same workflow was used for the PacBio HiFi samples reported in the manuscript. Reads retained for analysis are those mapping to the enzyme-defined template fragments.

They implement the study-specific workflow described in the manuscript Methods:

1. Convert HiFi BAM to FASTQ and map reads to the reference with BWA-MEM.
2. Keep complete `fwd`/`rev` read pairs.
3. Restrict reads to enzyme-defined reference fragments.
4. Annotate mismatches, insertions and deletions together with per-base quality, SM and SX.
5. Filter read pairs by `(average SM + average SX) >= 10` or `>= 20`.
6. Remove mutations shared by both members of a pair, then keep pairs with mismatch count `<= 2`.
7. Filter deletions whose flanking 3-bp qualities are all `>= 75`.
8. Summarise strand-aware mismatch/indel patterns and local sequence context.
9. Optionally split reads into enzyme-treatment groups A/B/C and repeat the summaries.

## Repository layout

```
scripts/python/   variation calling and BAM/SM/SX processing
scripts/r/        pair filtering, strand correction and summary statistics
scripts/perl/     pair-level mutation filters
scripts/shell/    length summary helper
pipeline/         relative-path wrappers for one sample
example/ref.fa    M13mp18 reference used in the analysis
```

## Dependencies

- Python 3 with `pysam`
- R with `stringr`, `data.table`, `tidyverse`, `ggplot2`, `tidyr`
- Perl
- `samtools`, `bwa`, `bamtools`

Create the environment with:

```bash
conda env create -f environment.yml
conda activate hifi-analysis
```

## Input

- PacBio HiFi BAM, with read names ending in `/fwd` or `/rev`
- Reference FASTA (`example/ref.fa` in this repository)

Raw or processed sequencing files should be downloaded from the GEO/SRA accession given in the manuscript. This repository contains code only.

## Run one sample

```bash
bash pipeline/run_one_sample.sh SAMPLE input.hifi_reads.bam example/ref.fa results/SAMPLE
```

Optional ABC split after the main run:

```bash
bash pipeline/run_abc_split.sh SAMPLE results/SAMPLE
```

Enzyme-fragment coordinates used by `Ex_ED_reads.R` and `Ex_ED_reads_new.R` (1-based, ±50 bp window):

- A: ClaI+HindIII, fragments 577-3470 and 3471-7224
- B: BtgI+HindIII, fragments 311-3705 and 3706-7224
- C: AfeI+PvuII, fragments 71-3983 and 3984-6904

## Notes for reuse

- SM/SX tags are read from BAM columns 22 and 24 of the original HiFi BAM. Confirm the tag order if the BAM was rewritten by another tool.
- `fwd`/`rev` suffixes are CCS strand labels, not the mapped genomic strand. Strand correction uses SAM FLAG.
- Some summary scripts assume a full sample and may stop if a tiny test subset contains no insertion/deletion after quality filtering.
- The historical analysis used internal absolute paths. The wrappers in `pipeline/` use relative paths so the workflow can be rerun from this repository.

## Citation

If you use these scripts, please cite the associated manuscript and this archived code release.

## License

MIT. See `LICENSE`.
