"""Metrics and confidence intervals."""
import numpy as np
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import roc_auc_score


def rmse(y, p):
    return float(np.sqrt(np.mean((np.asarray(y) - np.asarray(p)) ** 2)))


def evaluate(y, p, thr):
    y, p = np.asarray(y, float), np.asarray(p, float)
    out = {"rmse": rmse(y, p), "n": len(y)}
    if len(y) > 2 and np.ptp(p) > 1e-9 and np.ptp(y) > 1e-9:
        out["pearson"] = float(pearsonr(y, p)[0]); out["spearman"] = float(spearmanr(y, p)[0])
    else:
        out["pearson"] = out["spearman"] = float("nan")
    lab = y >= thr
    out["auroc"] = float(roc_auc_score(lab, p)) if 0 < lab.sum() < len(lab) else float("nan")
    return out


def boot_ci(values, n=4000, seed=0, alpha=0.05):
    """Percentile bootstrap of the MEAN over independent-ish units (here: outer folds x repeats)."""
    v = np.asarray([x for x in values if np.isfinite(x)], float)
    if len(v) < 2:
        return (float("nan"), float("nan"), float("nan"))
    rng = np.random.default_rng(seed)
    m = v[rng.integers(0, len(v), (n, len(v)))].mean(1)
    return float(v.mean()), float(np.quantile(m, alpha / 2)), float(np.quantile(m, 1 - alpha / 2))


def paired_boot(a, b, n=4000, seed=0):
    """Mean difference a-b over matched units with percentile CI."""
    d = np.asarray(a, float) - np.asarray(b, float)
    return boot_ci(d, n=n, seed=seed)
