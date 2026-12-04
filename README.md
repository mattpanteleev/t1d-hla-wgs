# WGS High-Resolution HLA Analysis and Type 1 Diabetes Genetics

This repository contains scripts accompanying the study of HLA alleles, haplotypes, and amino acid residues associated with type 1 diabetes (T1D) in a Russian cohort.

## Repository structure

| Directory | Description |
| --- | --- |
| [0_QC/](0_QC/) | Genotype quality control, relatedness analysis, and PCA |
| [1_genotyping/](1_genotyping/) | HLA genotyping and concordance analysis |
| [2_association/](2_association/) | Allele, haplotype, and amino acid association analysis |
| [supplementary/](supplementary/) | Supplementary files and Python dependencies |

## Installation

The Python scripts were tested with Python 3.9.25.

```bash
python3.9 -m venv .venv
source .venv/bin/activate
pip install -r supplementary/requirements.txt
```

PLINK 2, Nextflow, HLA-HD, Kourami, BIGDAWG, PyHLA, and PyPop require separate installations.

Input data and reference files must be provided separately.

## 0. Quality control and PCA

Quality control includes variant and sample filtering, sex checks, relatedness analysis, HWE filtering, LD pruning, and PCA using PLINK 2.

```bash
bash 0_QC/qc_plink.sh \
    /path/to/results/qc \
    /path/to/data/plink
```

The input directory must contain the cohort PGEN, PVAR, PSAM files and `high_ld.txt`.

## 1. HLA genotyping

HLA genotyping was performed using HLA-HD and Kourami.

Nextflow processes:

- [hlahd.nf](1_genotyping/hlahd.nf)
- [kourami.nf](1_genotyping/kourami.nf)

These processes require a caller workflow, reference files, and tool installations.

### Genotype concordance

Concordance between HLA-HD and Kourami is calculated at 1-, 2-, and 3-field resolutions.

```bash
python 1_genotyping/merging.py \
    --hlahd data/hlahd_calls.tsv \
    --kourami data/kourami_calls.tsv \
    --nom-g data/hla_nom_g.txt \
    --out-clean results/hlahd_cleaned.tsv \
    --out-conc results/concordance_summary.tsv
```

## 2. Association analysis

The association analyses use HLA genotypes, disease status, sex, PC1, PC2, and phased DQA1~DQB1~DRB1 haplotypes.

Disease status is encoded as 1 for controls and 2 for cases.

### BIGDAWG

Haplotype and amino acid association analysis.

Run from the directory containing `hla_bigdawg.xlsx`:

```bash
Rscript /path/to/repository/2_association/bigdawg_haplotypes_residues.R
```

The resulting haplotype association tables and amino acid targets are used in downstream analyses.

### PyHLA

Allele-level zygosity analysis.

```bash
bash 2_association/pyHLA_analysis.sh \
    data/pyhla_genotypes.txt \
    results/pyhla \
    /path/to/PyHLA
```

### PyPop

Population genetics analysis.

```bash
bash 2_association/pypop_analysis.sh \
    data/cohort.pop \
    results/pypop \
    data/pypop.ini
```

### Python package setup

Run the following commands from the repository root to resolve the package imports:

```bash
t1d_repo=$(pwd -P)
t1d_modules=$(mktemp -d)

ln -s "$t1d_repo/2_association/genotype" \
    "$t1d_modules/genotype_assos"

ln -s "$t1d_repo/2_association/AA/conditional_analysis" \
    "$t1d_modules/AA_conditional_analysis"

export PYTHONPATH="$t1d_modules"
```

### HLA genotype association analysis

Additive and conditional logistic regression, stratified HLA-B*39:01 association analysis, and minimum detectable effect size analysis.

```bash
python -m genotype_assos.run_hla_revision_analysis \
    --input data/cohort.tsv \
    --bigdawg data/haplotype_OR.txt \
    --output-dir results/genotype
```

Models adjust for sex, PC1, and PC2. Conditional models additionally adjust for selected HLA haplotype dosages.

Analysis parameters are defined in [config.py](2_association/genotype/config.py).

Output files:

- `Table_S1_Additive_Logit_Freq005.xlsx`
- `Table_S2b_Conditional_ClassII.xlsx`
- `Table_S3_B3901_Within_DR4DQ8.tsv`
- `Table_S4_MDES_Sensitivity.tsv`

### HLA amino acid dosage encoding

Converts HLA genotypes into amino acid dosages (0, 1, 2, or NA).

The study used IPD-IMGT/HLA protein alignments version 3.61.0.

```bash
python 2_association/AA/parser/hla_aa_encoder.py \
    --input data/cohort.tsv \
    --significant data/residue_targets.xlsx \
    --alignments data/imgt_alignments \
    --output results/aa_dosages.tsv
```

### Conditional amino acid association analysis

Tests amino acid residue associations with T1D using Firth logistic regression, adjusted for sex, PC1, PC2, and selected HLA haplotype dosages.

```bash
python -m AA_conditional_analysis.conditional_analysis \
    --input data/cohort.tsv \
    --dosages results/aa_dosages.tsv \
    --bigdawg data/haplotype_OR.txt \
    --output-dir results/aa_associations
```

Output files:

- `aa_conditional_results.tsv`
- `aa_conditional_results.xlsx`


## License

[MIT License](LICENSE)
