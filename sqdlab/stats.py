"""Small, explicit statistics for independent replicate energies and paired effects."""
from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import numpy as np
from scipy import stats
from scipy.optimize import brentq

Values = Sequence[float] | np.ndarray

# The mean a figure draws for an error over replicates, with one standard deviation as error bars (owner, 2026-11-23): 'geometric' (the
# geometric mean, the bars a factor exp(SD of the logs) around it; no mean over a value at or below zero) or 'arithmetic' (the mean, the
# bars +/- one SD). Every figure of every report follows it; the tables keep the geometric mean, and so does the configurations figure
# of the new loop, which draws its table's numbers (the front, D9).
FIGURE_ERROR_MEAN = 'geometric'


def figure_error_mean(values: Values) -> dict:
    """The figure mean of positive errors (:data:`FIGURE_ERROR_MEAN`): ``error_mean`` and the ends of its one-standard-deviation error bar,
    ``error_low`` and ``error_high`` (the mean itself with one replicate); NaN without any value, and under the geometric mean when one
    is at or below zero (a gap in the line, owner 2026-10-26)."""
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


def geometric_summary(values: Values) -> dict:
    """Replicates ``n``, geometric mean of positive errors, and the multiplicative standard error (``geom_sem_factor`` = exp(SEM of the logs)) and standard
    deviation (``geom_sd_factor`` = exp(SD of the logs): the run-to-run scatter) around it; NaN if any error is not positive."""
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if not len(x) or np.any(x <= 0):
        return {'n': len(x), 'geom_mean': np.nan, 'geom_sem_factor': np.nan, 'geom_sd_factor': np.nan}
    z = np.log(x)
    return {'n': len(x), 'geom_mean': float(np.exp(z.mean())),
            'geom_sem_factor': float(np.exp(stats.sem(z))) if len(z) > 1 else np.nan,
            'geom_sd_factor': float(np.exp(z.std(ddof=1))) if len(z) > 1 else np.nan}


def power_warning(n: int, alpha: float = 0.05, comparisons: int = 1) -> dict:
    """Exact two-sided sign-rank resolution, not a universal power estimate.

    2/2**n is the most favorable no-zero, no-tie outcome. Actual power also
    depends on effect size and variability; multiplicity can reduce it further.
    alpha/comparisons is a conservative familywise threshold, not BH's cutoff.
    """
    pmin = math.ldexp(1.0, 1 - n) if n else 1.0
    threshold = alpha / comparisons
    warning = (f'{n} independent pairs: even the most favorable exact two-sided '
               f'Wilcoxon outcome has p >= {pmin:g} > {threshold:g}.') if pmin > threshold else ''
    return {'n_pairs': n, 'min_two_sided_p': pmin, 'alpha': alpha, 'warning': warning}


def paired_t_power(effect_size: float, n: int, alpha: float = 0.05) -> float:
    """Power of the two-sided one-sample (paired) t-test at standardized effect ``effect_size``, n pairs.

    T' = (Z + ncp) / sqrt(V/df) with Z normal and V chi-square, so the power is the mean over quantiles of V
    of two normal tails. This replaces scipy's noncentral t (behind statsmodels' ``TTestPower.power``), which
    returns NaN at moderate noncentrality; the tests check it against ``TTestPower`` where that is finite."""
    df = n - 1
    critical = stats.t.ppf(1 - alpha / 2, df) * np.sqrt(stats.chi2.ppf((np.arange(4000) + 0.5) / 4000, df) / df)
    ncp = effect_size * math.sqrt(n)
    return float(np.mean(stats.norm.sf(critical - ncp) + stats.norm.cdf(-critical - ncp)))


def paired_power(log_differences: Values, fold: float = 1.2, alpha: float = 0.05, target_power: float = 0.8) -> dict:
    """Planning approximation under normal independent paired log differences.

    Report an effect-specific paired-t power and MDE. These are not retrospective
    evidence for an observed effect or a power calculation for Wilcoxon.
    """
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


def lognormality(values: Values) -> dict:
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


def sign_flip_p(differences: Values) -> dict:
    """Exact two-sided sign-flip test of a zero mean over independent units (one difference each): the share of the 2^n sign patterns whose
    mean is at least as far from zero as the observed one. ``floor``: the smallest p the units can give, 2 / 2^(units with a nonzero
    difference) (0.0625 with five seeds), since flipping a zero changes nothing."""
    d = np.asarray(differences, float)
    d = d[np.isfinite(d)]
    nonzero = int(np.count_nonzero(d))
    if not nonzero:
        return {'p': 1.0 if len(d) else np.nan, 'floor': 1.0 if len(d) else np.nan}
    signs = 1 - 2 * ((np.arange(2 ** len(d))[:, None] >> np.arange(len(d))) & 1)
    means = np.abs(signs @ d) / len(d)
    observed = abs(d.mean())
    return {'p': float(np.mean(means >= observed * (1 - 1e-12))), 'floor': math.ldexp(1.0, 1 - nonzero)}


def paired_effect(a: Values, b: Values) -> dict:
    """One difference per independent pair; caller establishes the pairing."""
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


def log_log_interpolation(x: Any, points_x: Any, points_y: Any) -> np.ndarray:
    """``points_y`` at ``x``, linear in log x and log y between the stored points (sorted by x); missing outside their range or where a
    stored value is not positive."""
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
