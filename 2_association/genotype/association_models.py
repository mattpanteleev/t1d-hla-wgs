import warnings

import numpy as np
from firthlogist import FirthLogisticRegression
from statsmodels.stats.multitest import multipletests


def fit_firth(design, outcome, *, alpha):
    # The first column is the predictor being tested.
    with warnings.catch_warnings(record=True) as messages:
        warnings.simplefilter("always")
        model = FirthLogisticRegression(
            fit_intercept=True, wald=False, test_vars=[0], alpha=alpha,
            max_iter=200, max_halfstep=50, pl_max_iter=200,
            pl_max_halfstep=50, tol=1e-6,
        ).fit(design, outcome)

    problems = [str(w.message) for w in messages
                if w.category.__name__ == "ConvergenceWarning"
                or issubclass(w.category, RuntimeWarning)]
    if problems:
        raise RuntimeError(" | ".join(problems))

    beta, se, p = model.coef_[0], model.bse_[0], model.pvals_[0]
    with np.errstate(over="ignore", under="ignore"):
        odds_ratio = np.exp(beta)
        lower, upper = np.exp(model.ci_[0])
    if not np.isfinite([beta, se, odds_ratio, lower, upper, p]).all() or not 0 <= p <= 1:
        raise RuntimeError("Invalid Firth estimates")
    if not 0 < lower <= odds_ratio <= upper:
        raise RuntimeError("Inconsistent profile confidence interval")
    return dict(Beta=beta, SE=se, OR=odds_ratio, L95=lower, U95=upper, P=p)

def bh(p_values):
    p = p_values.to_numpy(float)
    if not p.size or not np.isfinite(p).all() or ((p < 0) | (p > 1)).any():
        raise ValueError("BH requires a nonempty family of valid p-values")
    return multipletests(p, method="fdr_bh")[1]
