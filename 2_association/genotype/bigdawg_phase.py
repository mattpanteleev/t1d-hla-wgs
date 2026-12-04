import re
import pandas as pd

PHASE_LOCI = ("DQA1", "DQB1", "DRB1")
HAPLOTYPE_HEADER = "DQA1~DQB1~DRB1"
HAP_COLUMNS = ("DQA1~DQB1~DRB1.Hap1", "DQA1~DQB1~DRB1.Hap2")
HAPLOTYPE = re.compile(r"\d+:\d+[A-Z]?(?:~\d+:\d+[A-Z]?){2}")
TYPED_ALLELE = re.compile(r"(\d+:\d+)(?::\d+)*([A-Z]?)")
MISSING = {"", "NA", "N/A", "NaN", "."}


def _two_field(value, locus):
    match = TYPED_ALLELE.fullmatch(value.removeprefix(f"{locus}*"))
    if match is None:
        raise ValueError(f"Invalid HLA-{locus} genotype allele {value!r}")
    return match[1] + match[2]


def read_phased_haplotypes(data):
    missing = set(HAP_COLUMNS) - set(data.columns)
    if missing:
        raise ValueError(f"Missing phased BIGDAWG columns {', '.join(sorted(missing))}")
    phased = data[list(HAP_COLUMNS)]
    for col in HAP_COLUMNS:
        valid = phased[col].str.fullmatch(HAPLOTYPE, na=False)
        if not valid.all():
            raise ValueError(f"{col}: invalid three-locus haplotypes ({(~valid).sum()} rows)")

    left = phased[HAP_COLUMNS[0]].str.split("~", expand=True)
    right = phased[HAP_COLUMNS[1]].str.split("~", expand=True)
    # Check that phased alleles match the original unphased genotypes.
    for i, locus in enumerate(PHASE_LOCI):
        pair = [f"{locus}_1", f"{locus}_2"]
        if not set(pair).issubset(data.columns):
            continue
        typed = data[pair].apply(lambda col: col.str.strip()).dropna()
        typed = typed.loc[~typed.isin(MISSING).any(axis=1)]
        first, second = (typed[col].map(lambda a: _two_field(a, locus)) for col in pair)
        a, b = left.loc[typed.index, i], right.loc[typed.index, i]
        concordant = (first.eq(a) & second.eq(b)) | (first.eq(b) & second.eq(a))
        if not concordant.all():
            raise ValueError(f"BIGDAWG phase disagrees with HLA-{locus} in {(~concordant).sum()} samples")
    return phased


def bigdawg_covariates(path, phased, *, allow_unobserved=False):
    source = pd.read_csv(path, sep="\t", dtype={HAPLOTYPE_HEADER: str, "sig": str}, keep_default_na=False)
    missing = {HAPLOTYPE_HEADER, "sig"} - set(source.columns)
    if missing:
        raise ValueError(f"Missing BIGDAWG columns in {path.name}: {', '.join(sorted(missing))}")
    selected = source.loc[source["sig"].str.strip().eq("*")].copy()
    names = selected[HAPLOTYPE_HEADER]
    if names.empty or names.duplicated().any() or not names.str.fullmatch(HAPLOTYPE, na=False).all():
        raise ValueError(f"{path.name} requires unique three-locus haplotypes marked sig=*")

    observed = names.isin(phased.to_numpy().ravel())
    if not observed.any() or (not allow_unobserved and not observed.all()):
        raise ValueError("Selected BIGDAWG haplotypes are absent from the phased study cohort")
    doses = pd.DataFrame({hap: phased.eq(hap).sum(axis=1) for hap in names[observed]})
    return doses, selected
