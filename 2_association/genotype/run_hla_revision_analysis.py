#!/usr/bin/env python3

import argparse
import math
import sys
import warnings
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.optimize import brentq
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio
from statsmodels.stats.power import NormalIndPower
from statsmodels.stats.proportion import proportion_effectsize
from statsmodels.tools.sm_exceptions import (
    ConvergenceWarning, PerfectSeparationError, PerfectSeparationWarning,
)

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from genotype_assos.association_models import bh, fit_firth
from genotype_assos.bigdawg_phase import HAP_COLUMNS, PHASE_LOCI as CLASSII, bigdawg_covariates, read_phased_haplotypes
from genotype_assos.config import (
    ALPHA, COVARIATES, DR4_DQ8, DR4_DQ8_SUBGROUP,
    EXPECTED_CASES, EXPECTED_CONTROLS, FREQ_MIN, FREQ_TAG, LOCI,
    LOGIT_SE_MAX, MDES_CONTROL_FREQS, MDES_POWER, MISSING,
    PCS, S1_FDR_COLUMN,
)


def load_data(path):
    data = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    allele_columns = [f"{locus}_{copy}" for locus in LOCI for copy in (1, 2)]
    required = {"ID", "case_control", "sex", *PCS, *allele_columns, *HAP_COLUMNS}
    missing = required - set(data.columns)
    if missing:
        raise ValueError(f"Missing required columns {sorted(missing)}")
    data["ID"] = data["ID"].str.replace(r"\.0$", "", regex=True)
    data = data.set_index("ID", verify_integrity=True)
    binary_codes = {"1": 0, "2": 1}
    data["y"] = data.case_control.map(binary_codes)
    if data.y.isna().any() or data.y.value_counts().to_dict() != {1: EXPECTED_CASES, 0: EXPECTED_CONTROLS}:
        raise ValueError(f"Unexpected cohort. Expected {EXPECTED_CASES} cases and {EXPECTED_CONTROLS} controls")

    if data[[*PCS, "sex", *HAP_COLUMNS]].isin(MISSING).any().any():
        raise ValueError("PCA, sex and both phased haplotypes must be complete")
    data["sex_bin"] = data.sex.map(binary_codes)
    data[PCS] = data[PCS].astype(float)
    if data[COVARIATES].isna().any().any():
        raise ValueError("PCA and sex covariates must be complete and sex coded as 1 or 2")
    return data, read_phased_haplotypes(data)


def counts(dose, y):
    affected = y.loc[dose.index].eq(1)
    n_case = int(affected.sum())
    n_ctrl = len(dose) - n_case
    count_case = int(dose[affected].sum())
    count_ctrl = int(dose[~affected].sum())
    count_total = count_case + count_ctrl
    return {
        "N_case": n_case, "N_ctrl": n_ctrl, "Count_case": count_case, "Count_ctrl": count_ctrl,
        "Count_total": count_total, "Freq_case": count_case / (2 * n_case),
        "Freq_ctrl": count_ctrl / (2 * n_ctrl), "Freq": count_total / (2 * len(dose)),
    }


def dosages(data):
    alleles = {}
    for locus in LOCI:
        pair = data[[f"{locus}_1", f"{locus}_2"]]
        pair = pair.loc[~pair.isin(MISSING).any(axis=1)]
        copy_counts = Counter(pair.to_numpy().ravel())
        for name, copies in sorted(copy_counts.items()):
            freq = copies / (2 * len(pair))
            if freq >= FREQ_MIN:
                dose = pair.eq(name).sum(axis=1).astype(int)
                alleles[name] = (locus, dose, counts(dose, data.y))
    return alleles


def fit_model(dose, nuisance, y, label, force_firth=False):
    outcome = y.loc[dose.index].to_numpy(int)
    x = pd.concat([dose.rename("target"), nuisance.loc[dose.index]], axis=1).to_numpy(float)
    separated = any(x[outcome == group, 0].sum() == 0 for group in (0, 1))
    trigger = ""
    if force_firth:
        trigger = "Prespecified"
    elif separated:
        trigger = "No_copies_in_group"

    if not trigger:
        try:
            x_with_intercept = sm.add_constant(x, has_constant="add")
            with warnings.catch_warnings(record=True) as messages:
                warnings.simplefilter("always")
                model = sm.Logit(outcome, x_with_intercept).fit(disp=False, maxiter=200)
            beta, se, p = map(float, (model.params[1], model.bse[1], model.pvalues[1]))
            bad_warnings = any(issubclass(msg.category, (
                ConvergenceWarning, PerfectSeparationWarning, RuntimeWarning,
            )) for msg in messages)
            if not model.mle_retvals["converged"] or bad_warnings:
                trigger = "Logit_nonconvergence_or_separation"
            elif not np.isfinite([beta, se, p]).all():
                trigger = "Logit_nonfinite"
            elif se > LOGIT_SE_MAX:
                trigger = f"Dose_SE_gt_{LOGIT_SE_MAX:g}"
            else:
                lower, upper = np.exp(model.conf_int(alpha=ALPHA)[1])
                return {
                    "Beta": beta, "SE": se, "OR": math.exp(beta), "L95": lower, "U95": upper,
                    "P": p, "Method": "Standard_Logit", "Fit_trigger": "",
                }
        except (PerfectSeparationError, np.linalg.LinAlgError, FloatingPointError, OverflowError):
            trigger = "Logit_fit_failure"

    try:
        fit = fit_firth(x, outcome, alpha=ALPHA)
    except RuntimeError as error:
        raise RuntimeError(f"Firth fit or profile failed for {label}: {error}") from error
    return {**fit, "Method": "Firth_Penalized", "Fit_trigger": trigger}


def additive_test(data, alleles):
    records = []
    for name, (locus, dose, counts) in alleles.items():
        fit = fit_model(dose, data[COVARIATES], data.y, label=name)
        records.append({"Locus": locus, "Allele": name, **counts, **fit})
    result = pd.DataFrame(records).rename(columns={"P": "P_logit"})
    if result.empty:
        raise ValueError(f"No alleles meet Freq >= {FREQ_MIN:g}")
    result[S1_FDR_COLUMN] = bh(result.P_logit)
    return result


def run_conditional(data, targets, adjustment, unadjusted):
    if not targets:
        return unadjusted.head(0).drop(columns=S1_FDR_COLUMN).assign(P_cond=np.nan, P_FDR_cond=np.nan)

    records = []
    covariates = pd.concat([adjustment, data[COVARIATES]], axis=1)
    p_base = unadjusted.set_index("Allele").P_logit
    for name, (locus, dose, counts) in targets.items():
        fit = fit_model(dose, covariates, data.y, force_firth=True, label=f"class II {name}")
        records.append({
            "Locus": locus, "Allele": name, "P_logit": p_base[name], **counts, **fit,
        })
    result = pd.DataFrame(records).rename(columns={"P": "P_cond"})
    result["P_FDR_cond"] = bh(result.P_cond)
    return result


def stratified_b(data, phased):
    b_calls = data[["B_1", "B_2"]]
    known = ~b_calls.isin(MISSING).any(axis=1)
    carrier = b_calls.eq("B*39:01").any(axis=1).astype(int)
    masks = {
        "DR4-DQ8+": phased.isin(DR4_DQ8).any(axis=1),
        f"{DR4_DQ8_SUBGROUP}+": phased.eq(DR4_DQ8_SUBGROUP).any(axis=1),
    }
    records = []
    for label, mask in masks.items():
        dose = carrier.loc[mask & known]
        affected = data.y.loc[dose.index].eq(1)
        a, b = int(dose[affected].sum()), int((1 - dose[affected]).sum())
        c, d = int(dose[~affected].sum()), int((1 - dose[~affected]).sum())
        counts = [[a, b], [c, d]]
        fisher = fisher_exact(counts, alternative="two-sided")
        exact = odds_ratio(counts, kind="conditional")
        interval = exact.confidence_interval(confidence_level=1 - ALPHA)
        firth = fit_model(dose, data[COVARIATES], data.y, force_firth=True, label=label)
        records.append({
            "Stratum": label, "N": len(dose), "N_case": a + b, "N_ctrl": c + d,
            "Case_B3901_pos": a, "Case_B3901_neg": b, "Ctrl_B3901_pos": c, "Ctrl_B3901_neg": d,
            "OR_Fisher": fisher.statistic, "OR_exact_conditional": exact.statistic,
            "L95_exact": interval.low, "U95_exact": interval.high, "P_FET": fisher.pvalue,
            "OR_Firth": firth["OR"], "L95_Firth": firth["L95"], "U95_Firth": firth["U95"],
            "P_Firth": firth["P"],
        })
    return pd.DataFrame(records)


def mdes(n_cases, n_ctrl, n_tests):
    power = NormalIndPower()
    n1, n2 = 2 * n_cases, 2 * n_ctrl
    rows = []
    for family, m in ((f"Bonferroni_{FREQ_TAG}", n_tests), ("Nominal", 1)):
        alpha = ALPHA / m
        for af in MDES_CONTROL_FREQS:
            def achieved(case_af):
                h = abs(proportion_effectsize(case_af, af))
                return float(power.power(h, nobs1=n1, alpha=alpha, ratio=n2/n1, alternative="two-sided"))

            row = {"Threshold": family, "Tests_m": m, "Alpha": alpha, "AF": af,
                   "N_alleles_case": n1, "N_alleles_ctrl": n2, "Target_power": MDES_POWER}
            for direction, bounds, extreme in (("risk", (af, 1.0), 1.0), ("prot", (0.0, af), 0.0)):
                max_power = achieved(extreme)
                case_af = (
                    brentq(lambda q: achieved(q) - MDES_POWER, *bounds, xtol=1e-13)
                    if max_power >= MDES_POWER else np.nan
                )
                row[f"OR_{direction}"] = case_af * (1 - af) / ((1 - case_af) * af)
                row[f"AF_case_{direction}"] = case_af
                row[f"Max_power_{direction}"] = max_power
            rows.append(row)
    return pd.DataFrame(rows)


def save_excel(path, tables):
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        for sheet_name, table in tables.items():
            table.to_excel(writer, sheet_name=sheet_name, index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Cohort TSV with diploid and phased HLA calls")
    parser.add_argument("--bigdawg", type=Path, required=True, help="BIGDAWG three-locus haplotype OR table")
    parser.add_argument("--output-dir", type=Path, required=True, help="Directory for association and MDES results")
    args = parser.parse_args()

    data, phased = load_data(args.input)
    alleles = dosages(data)
    primary = additive_test(data, alleles)
    hap_doses, selected = bigdawg_covariates(args.bigdawg, phased)
    significant = ~primary.Locus.isin(CLASSII) & (primary.P_logit < ALPHA)
    target_alleles = {name: alleles[name] for name in sorted(primary.loc[significant, "Allele"])}
    conditional = run_conditional(data, target_alleles, hap_doses, primary)
    strata = stratified_b(data, phased)
    mdes_results = mdes(int(data.y.sum()), int(data.y.eq(0).sum()), len(primary))

    output = args.output_dir
    output.mkdir(parents=True, exist_ok=True)
    save_excel(output / f"Table_S1_Additive_Logit_{FREQ_TAG}.xlsx", {
        "_".join(PCS): primary.rename(columns={"P_logit": "P_val", S1_FDR_COLUMN: "P_adj"}),
    })
    save_excel(output / "Table_S2b_Conditional_ClassII.xlsx", {
        "Conditional_ClassII": conditional.rename(columns={"P_cond": "P_val", "P_FDR_cond": "P_adj"}),
        "BigDAWG_covariates": selected,
    })
    strata.to_csv(output / "Table_S3_B3901_Within_DR4DQ8.tsv", sep="\t", index=False, float_format="%.16g")
    mdes_results.to_csv(output / "Table_S4_MDES_Sensitivity.tsv", sep="\t", index=False, float_format="%.16g")


if __name__ == "__main__":
    main()
