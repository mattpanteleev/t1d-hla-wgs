#!/usr/bin/env python3

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ALPHA = 0.05
FREQ_MIN = 0.05
MISSING = {"", "NA", "N/A", "NaN", "."}
MARKER = re.compile(r"(?:DQA1|DQB1|DRB1|DPB1)_-?[1-9]\d*_[ACDEFGHIKLMNPQRSTVWY]")


if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from AA_conditional_analysis.association_models import bh, fit_firth
from AA_conditional_analysis.bigdawg_phase import bigdawg_covariates, read_phased_haplotypes


def load_tsv(path):
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, encoding="utf-8-sig")
    if not isinstance(df.index, pd.RangeIndex):
        raise ValueError(f"{path.name}: inconsistent number of fields")
    if "Sample_ID" not in df:
        df = df.rename(columns={"ID": "Sample_ID"})
    if "Sample_ID" not in df or df.empty:
        raise ValueError(f"{path.name}: no sample IDs or no samples")
    df["Sample_ID"] = df["Sample_ID"].str.strip().str.replace(r"\.0$", "", regex=True)
    if df["Sample_ID"].eq("").any():
        raise ValueError(f"{path.name}: empty sample IDs")
    return df.set_index("Sample_ID", verify_integrity=True)


def read_dosages(path):
    df = load_tsv(path)
    if not len(df.columns) or any(not MARKER.fullmatch(col) for col in df.columns):
        raise ValueError("Expected amino acid columns such as DQA1_-16_L")
    df = df.mask(df.isin(MISSING)).apply(pd.to_numeric)
    if not (df.isna() | df.isin([0, 1, 2])).to_numpy().all():
        raise ValueError("Dosages must be 0, 1, 2 or NA")
    return df


def read_clinical(path, samples, bigdawg):
    df = load_tsv(path).loc[samples]
    status_col = "Status" if "Status" in df else "case_control"
    codes = {"1": 0, "2": 1}
    status = df[status_col].str.strip().map(codes)
    covariates = df[["PC1", "PC2"]].copy()
    covariates = covariates.mask(covariates.isin(MISSING)).astype(float).replace([np.inf, -np.inf], np.nan)
    covariates["sex_bin"] = df["sex"].str.strip().map(codes)
    if status.isna().any() or covariates.isna().any().any():
        raise ValueError("Expected status and sex coded as 1/2 and finite PC1/PC2")
    phased = read_phased_haplotypes(df)
    doses, _ = bigdawg_covariates(bigdawg, phased, allow_unobserved=True)
    return status, pd.concat([covariates, doses], axis=1)


def analyze(matrix, outcome, covariates, min_freq):
    rows = []
    for marker, values in matrix.items():
        gene, position, residue = marker.split("_")
        dose = values.dropna()
        y = outcome.loc[dose.index].to_numpy()
        n_case, n_ctrl = int(y.sum()), int((y == 0).sum())
        copies_case = int(dose[y == 1].sum())
        copies_ctrl = int(dose[y == 0].sum())
        freq = (copies_case + copies_ctrl) / (2 * len(dose)) if len(dose) else np.nan
        row = {
            "Locus": gene, "Position": int(position), "Residue": residue, "Marker": marker,
            "N": len(dose), "N_case": n_case, "N_ctrl": n_ctrl, "N_missing": len(values) - len(dose),
            "Copies_case": copies_case, "Copies_ctrl": copies_ctrl, "Freq": freq,
            "Freq_case": copies_case / (2 * n_case) if n_case else np.nan,
            "Freq_ctrl": copies_ctrl / (2 * n_ctrl) if n_ctrl else np.nan,
            "Beta": np.nan, "SE": np.nan, "OR": np.nan, "L95": np.nan, "U95": np.nan,
            "P_cond": np.nan, "Fit_status": "ok", "Fit_note": "",
        }
        if dose.empty:
            row["Fit_status"] = "no_complete_dosage"
        elif freq < min_freq:
            row["Fit_status"] = "below_freq"
        elif dose.nunique() < 2:
            row["Fit_status"] = "constant_dosage"
        elif not n_case or not n_ctrl:
            row["Fit_status"] = "one_phenotype"
        else:
            X = np.column_stack((dose.to_numpy(), covariates.loc[dose.index].to_numpy(float)))
            # Check rank including the intercept before fitting.
            if np.linalg.matrix_rank(np.column_stack((np.ones(len(dose)), X))) < X.shape[1] + 1:
                row["Fit_status"] = "collinear_design"
            else:
                try:
                    fit = fit_firth(X, y, alpha=ALPHA)
                    row["P_cond"] = fit.pop("P")
                    row.update(fit)
                except (ValueError, RuntimeError, np.linalg.LinAlgError) as error:
                    row["Fit_status"] = "fit_failed"
                    row["Fit_note"] = str(error)
        rows.append(row)

    results = pd.DataFrame(rows)
    tested = results["P_cond"].notna()
    results["P_FDR_cond"] = np.nan
    if tested.any():
        results.loc[tested, "P_FDR_cond"] = bh(results.loc[tested, "P_cond"])
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Clinical TSV with phased HLA haplotypes")
    parser.add_argument("--dosages", type=Path, required=True, help="Amino acid dosage TSV")
    parser.add_argument("--bigdawg", type=Path, required=True, help="BIGDAWG three-locus haplotype OR table")
    parser.add_argument("--output-dir", type=Path, required=True, help="Directory for the TSV and XLSX results")
    parser.add_argument("--min-freq", type=float, default=FREQ_MIN, help="Minimum residue frequency (default: %(default)s)")
    args = parser.parse_args()
    if not 0 <= args.min_freq <= 1:
        parser.error("--min-freq must be between 0 and 1")
    tsv = args.output_dir / "aa_conditional_results.tsv"
    xlsx = tsv.with_suffix(".xlsx")
    if {tsv.resolve(), xlsx.resolve()} & {p.resolve() for p in (args.input, args.dosages, args.bigdawg)}:
        parser.error("Output must not overwrite an input file")

    dosages = read_dosages(args.dosages)
    status, covariates = read_clinical(args.input, dosages.index, args.bigdawg)
    results = analyze(dosages, status, covariates, args.min_freq)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    results.to_csv(tsv, sep="\t", index=False, na_rep="NA", float_format="%.16g")
    results.to_excel(xlsx, sheet_name="Conditional_AA", index=False, engine="openpyxl")


if __name__ == "__main__":
    main()
