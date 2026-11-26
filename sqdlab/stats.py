"""Small, explicit statistics for independent replicate energies and paired effects."""
from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
from numpy.typing import ArrayLike
from scipy import stats
from scipy.optimize import brentq

Values = Sequence[float] | np.ndarray

# the mean every figure draws of an error over replicates, bars one SD: 'geometric' (bars a factor exp(SD of logs)) or 'arithmetic'
FIGURE_ERROR_MEAN = 'geometric'


def figure_error_mean(values: Values) -> dict[str, float]:
    """``error_mean`` and its one-SD bar ``error_low``, ``error_high`` under :data:`FIGURE_ERROR_MEAN`.

    NaN without values, and under the geometric mean with a value <= 0."""
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if not len(x) or (FIGURE_ERROR_MEAN == 'geometric' and np.any(x <= 0)):
        return {'error_mean': np.nan, 'error_low': np.nan, 'error_high': np.nan}
    if FIGURE_ERROR_MEAN == 'geometric':
        z = np.log(x)
        centre, factor = np.exp(z.mean()), np.exp(z.std(ddof=1)) if len(z) > 1 else 1.0
        return {'error_mean': float(centre), 'error_low': float(centre / factor), 'error_high': float(centre * factor)}
    spread = x.std(ddof=1) if len(x) > 1 else 0.0
    return {'error_mean': float(x.mean()), 'error_low': float(x.mean() - spread), 'error_high': float(x.mean() + spread)}


def figure_error_mean_text() -> str:
    """The figure mean as a caption names it."""
    return f'{FIGURE_ERROR_MEAN} mean'


def geometric_summary(values: Values) -> dict[str, float]:
    """``n``, ``geom_mean`` and the factors exp(SEM of logs) ``geom_sem_factor`` and exp(SD of logs) ``geom_sd_factor``; NaN if a value <= 0."""
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if not len(x) or np.any(x <= 0):
        return {'n': len(x), 'geom_mean': np.nan, 'geom_sem_factor': np.nan, 'geom_sd_factor': np.nan}
    z = np.log(x)
    return {'n': len(x), 'geom_mean': float(np.exp(z.mean())),
            'geom_sem_factor': float(np.exp(stats.sem(z))) if len(z) > 1 else np.nan,
            'geom_sd_factor': float(np.exp(z.std(ddof=1))) if len(z) > 1 else np.nan}


def power_warning(n: int, alpha: float = 0.05, comparisons: int = 1) -> dict[str, float | str]:
    """The smallest exact two-sided Wilcoxon p of ``n`` pairs, 2/2**n, and a warning when it exceeds alpha/comparisons."""
    pmin = math.ldexp(1.0, 1 - n) if n else 1.0
    threshold = alpha / comparisons
    warning = (f'{n} independent pairs: even the most favorable exact two-sided '
               f'Wilcoxon outcome has p >= {pmin:g} > {threshold:g}.') if pmin > threshold else ''
    return {'n_pairs': n, 'min_two_sided_p': pmin, 'alpha': alpha, 'warning': warning}


def paired_t_power(effect_size: float, n: int, alpha: float = 0.05) -> float:
    """Power of the two-sided paired t-test at standardized effect ``effect_size`` and ``n`` pairs.

    The mean over chi-square quantiles of two normal tails: scipy's noncentral t returns NaN at moderate noncentrality."""
    df = n - 1
    critical = stats.t.ppf(1 - alpha / 2, df) * np.sqrt(stats.chi2.ppf((np.arange(4000) + 0.5) / 4000, df) / df)
    ncp = effect_size * math.sqrt(n)
    return float(np.mean(stats.norm.sf(critical - ncp) + stats.norm.cdf(-critical - ncp)))


def paired_power(log_differences: Values, fold: float = 1.2, alpha: float = 0.05, target_power: float = 0.8) -> dict[str, float]:
    """Paired-t power at ``fold``, the detectable fold and the pairs needed, for planning under normal paired log differences."""
    d = np.asarray(log_differences, float)
    d = d[np.isfinite(d)]
    n = len(d)
    out = {'power_for_fold': np.nan, 'planning_fold': fold, 'mde_fold': np.nan, 'n_needed': np.nan}
    if n < 3 or fold <= 1:
        return out
    sd = d.std(ddof=1)
    if sd <= 0:
        return out

    def power(effect: float, count: int) -> float:
        return paired_t_power(effect / sd, count, alpha)

    out['power_for_fold'] = power(np.log(fold), n)
    hi = sd
    while power(hi, n) < target_power:
        hi *= 2
    out['mde_fold'] = float(np.exp(brentq(lambda e: power(e, n) - target_power, 0, hi)))
    lo, hi = 2, 4
    while power(np.log(fold), hi) < target_power and hi < 1_000_000:
        hi *= 2
    if hi < 1_000_000:
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if power(np.log(fold), mid) >= target_power:
                hi = mid
            else:
                lo = mid
        out['n_needed'] = lo if power(np.log(fold), lo) >= target_power else hi
    return out


def lognormality(values: Values) -> dict[str, float | str]:
    """Shapiro-Wilk p-values of the errors and of their logarithms, with the reasons a test is uninformative."""
    x = np.asarray(values, float)
    x = x[np.isfinite(x)]
    result = {'n': len(x), 'nonpositive': int((x <= 0).sum()), 'shapiro_raw_p': np.nan, 'shapiro_log_p': np.nan, 'warning': ''}
    notes = []
    if len(x) < 3:
        notes.append('Fewer than 3 observations: normality cannot be tested.')
    elif np.ptp(x) == 0:
        notes.append('Constant observations: normality test is uninformative.')
    elif len(x) > 5000:
        notes.append('More than 5000 observations: Shapiro p-values omitted.')
    else:
        result['shapiro_raw_p'] = float(stats.shapiro(x).pvalue)
        if (x > 0).all():
            result['shapiro_log_p'] = float(stats.shapiro(np.log(x)).pvalue)
            if result['shapiro_log_p'] < 0.05:
                notes.append('Log-normality rejected at unadjusted alpha=0.05.')
    if (x <= 0).any():
        notes.append('Nonpositive errors: no logarithms or geometric summary; inspect numerical accuracy.')
    if len(x) < 10:
        notes.append('Small sample: failure to reject does not establish log-normality.')
    result['warning'] = ' '.join(notes)
    return result


def bh_adjust(pvalues: Values) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values; missing p-values stay missing."""
    p = np.asarray(pvalues, float)
    out = np.full(p.shape, np.nan)
    good = np.flatnonzero(np.isfinite(p))
    order = good[np.argsort(p[good])]
    if len(order):
        scaled = p[order] * len(order) / np.arange(1, len(order) + 1)
        out[order] = np.minimum(1, np.minimum.accumulate(scaled[::-1])[::-1])
    return out


def sign_flip_p(differences: Values) -> dict[str, float]:
    """Exact two-sided sign-flip ``p`` of a zero mean over independent differences, and its ``floor``, 2 / 2^(nonzero differences)."""
    d = np.asarray(differences, float)
    d = d[np.isfinite(d)]
    nonzero = int(np.count_nonzero(d))
    if not nonzero:
        return {'p': 1.0 if len(d) else np.nan, 'floor': 1.0 if len(d) else np.nan}
    signs = 1 - 2 * ((np.arange(2 ** len(d))[:, None] >> np.arange(len(d))) & 1)
    means = np.abs(signs @ d) / len(d)
    observed = abs(d.mean())
    return {'p': float(np.mean(means >= observed * (1 - 1e-12))), 'floor': math.ldexp(1.0, 1 - nonzero)}


def paired_effect(a: Values, b: Values) -> dict[str, float | str]:
    """Fold, win rate, Wilcoxon p and power of ``b`` against ``a``, one positive error each per independent pair."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) != len(b) or not np.all(np.isfinite(a) & np.isfinite(b) & (a > 0) & (b > 0)):
        raise ValueError('Paired energies need equally sized, finite, positive errors')
    d = np.log(b) - np.log(a)
    n_nonzero = int(np.count_nonzero(d))
    out = {**power_warning(n_nonzero), **paired_power(d), 'n': len(d),
           'fold': float(np.exp(d.mean())) if len(d) else np.nan,
           'win_rate': float((d < 0).mean()) if len(d) else np.nan, 'p': np.nan}
    if len(d) >= 2:
        if not n_nonzero:
            out['p'] = 1.0
        else:
            out['p'] = float(stats.wilcoxon(d, method=stats.PermutationMethod(n_resamples=9999, random_state=0)).pvalue)
    return out


def log_log_interpolation(x: ArrayLike, points_x: ArrayLike, points_y: ArrayLike) -> np.ndarray:
    """``points_y`` at ``x``, linear in log x and log y between the points; NaN outside their range, non-positive points ignored."""
    px, py = np.asarray(points_x, float), np.asarray(points_y, float)
    good = np.isfinite(px) & np.isfinite(py) & (px > 0) & (py > 0)
    px, py = px[good], py[good]
    x = np.asarray(x, float)
    if not len(px):
        return np.full(x.shape, np.nan)
    order = np.argsort(px)
    px, py = px[order], py[order]
    inside = np.isfinite(x) & (x >= px[0]) & (x <= px[-1])
    out = np.full(x.shape, np.nan)
    out[inside] = np.exp(np.interp(np.log(x[inside]), np.log(px), np.log(py)))
    return out
