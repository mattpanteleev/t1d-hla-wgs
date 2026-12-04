# HLA genotype association analysis

Tests associations between HLA alleles and type 1 diabetes using additive and conditional logistic regression, stratified analysis, and statistical power analysis.

## Requirements

Python 3.9.25.

```bash
pip install -r requirements.txt
```

## Input

- `--input` — TSV file with sample IDs, disease status (1 = control, 2 = case), sex, PC1, PC2, HLA genotypes, and phased DQA1~DQB1~DRB1 haplotypes.
- `--bigdawg` — BIGDAWG haplotype association results.
- `--output-dir` — output directory.

Analysis settings, including HLA loci, minimum allele frequency (0.05), and haplotype strata, are defined in `config.py`.

## Usage

Run from the repository root:

```bash
python -m genotype.run_hla_revision_analysis \
    --input data/cohort.tsv \
    --bigdawg data/haplotype_OR.txt \
    --output-dir results/genotype_associations
```

## Output

| File | Analysis |
|---|---|
| `Table_S1_Additive_Logit_Freq005.xlsx` | Additive allele association analysis |
| `Table_S2b_Conditional_ClassII.xlsx` | Conditional Firth logistic regression |
| `Table_S3_B3901_Within_DR4DQ8.tsv` | Stratified HLA-B*39:01 association analysis |
| `Table_S4_MDES_Sensitivity.tsv` | Minimum detectable effect sizes at 80% power |

Association models account for sex, PC1, and PC2. Conditional models additionally adjust for selected HLA haplotype dosages. Benjamini–Hochberg correction is applied to primary and conditional tests separately.
