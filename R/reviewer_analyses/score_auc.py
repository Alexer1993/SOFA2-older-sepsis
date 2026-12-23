"""Supplementary Table 4, MIMIC score only. Never write admission rows to outputs."""
import argparse
import sys
import numpy as np
import pandas as pd


def weighted_auc(y: np.ndarray, score: np.ndarray, weights: np.ndarray) -> float:
    score = score.astype(int)
    y = y.astype(bool)
    max_score = int(score.max())
    cases = np.bincount(score[y], weights=weights[y], minlength=max_score + 1)
    controls = np.bincount(score[~y], weights=weights[~y], minlength=max_score + 1)
    n_cases = cases.sum()
    n_controls = controls.sum()
    if n_cases == 0 or n_controls == 0:
        return np.nan
    controls_lower = np.cumsum(controls) - controls
    numerator = np.sum(cases * (controls_lower + 0.5 * controls))
    return float(numerator / (n_cases * n_controls))


def paired(data, horizons=(3, 7, 14, 28), B=2000, seed=20260830):
    """First-appearance coding, one draw per patient, shared weights across both scores and all days."""
    required = ["id", "time", "status", "sofa2", "sofa"]
    if not len(data) or data[required].isna().any().any() or (data.id.astype(str).str.strip() == "").any():
        raise ValueError("Incomplete paired panel")
    values = data[required[1:]].to_numpy(dtype=float)
    if not np.isfinite(values).all() or not data.status.isin([0, 1]).all() or B < 1:
        raise ValueError("Bad times, status, scores or replicate count")
    scores = values[:, 2:]
    if ((scores < 0) | (scores > 24) | (scores != np.floor(scores))).any():
        raise ValueError("Check the discrete SOFA fields. Do not truncate or filter admissions.")
    ids, subjects = pd.factorize(data.id, sort=False)
    n = len(subjects)
    y = [(values[:, 1] == 1) & (values[:, 0] <= t) for t in horizons]
    def evaluate(w):
        return np.array([[weighted_auc(label, score, w) for score in scores.T] for label in y])
    point = evaluate(np.ones(len(ids)))
    rng = np.random.default_rng(seed)
    boot = np.empty((B, len(horizons)))
    for b in range(B):
        sampled = rng.integers(0, n, size=n)
        weights = np.bincount(sampled, minlength=n).astype(float)[ids]
        a = evaluate(weights)
        boot[b, :] = a[:, 0] - a[:, 1]
    lower, upper = np.nanquantile(boot, (0.025, 0.975), axis=0)
    return pd.DataFrame(dict(day=horizons, SOFA2=point[:, 0], SOFA=point[:, 1],
                             delta=point[:, 0] - point[:, 1], lower=lower, upper=upper,
                             valid=np.isfinite(boot).sum(axis=0)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--days", type=int, nargs="+", required=True)
    parser.add_argument("--B", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    args = parser.parse_args()
    paired(pd.read_csv(sys.stdin), args.days, args.B, args.seed).to_csv(sys.stdout, index=False)
