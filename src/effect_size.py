"""Shared Welch's t-test + Hedges' g + 95% CI helper, used by dataset pipelines.

Hedges' g (small-sample bias-corrected Cohen's d) is computed here as a
standardized, supplementary effect size (Supplementary Results in the
manuscript); the manuscript's primary reported effect estimate is the
DESeq2 log2 fold change and its 95% CI, not Hedges' g -- g is useful for
comparing effect magnitude across genes on a unitless scale, but the
DESeq2 estimate is on the biologically interpretable log2FC scale and
comes from the model actually used for inference. Cohen's d is retained
in the output dict only as an intermediate (pre-correction) value for
reference. The CI on g uses the standard Hedges & Olkin (1985)
delta-method variance estimate, Var(g) = J^2 * Var(d), Var(d) =
(n1+n2)/(n1*n2) + d^2/(2*(n1+n2)), with a normal-approximation 95%
interval (g +/- 1.96*SE(g)).
"""
import numpy as np
from scipy import stats


def welch_stats(a, b) -> dict:
    """Welch's t-test plus Hedges' g (bias-corrected pooled-SD effect size,
    with delta-method 95% CI) and a separate 95% CI for the raw mean difference."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    n1, n2 = len(a), len(b)
    m1, m2 = a.mean(), b.mean()
    s1, s2 = a.std(ddof=1), b.std(ddof=1)

    sp = np.sqrt(((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / (n1 + n2 - 2))
    cohens_d = (m1 - m2) / sp
    J = 1 - (3 / (4 * (n1 + n2 - 2) - 1))
    hedges_g = cohens_d * J
    var_d = (n1 + n2) / (n1 * n2) + cohens_d**2 / (2 * (n1 + n2))
    se_g = J * np.sqrt(var_d)

    se = np.sqrt(s1**2 / n1 + s2**2 / n2)
    dfw = (s1**2 / n1 + s2**2 / n2) ** 2 / ((s1**2 / n1) ** 2 / (n1 - 1) + (s2**2 / n2) ** 2 / (n2 - 1))
    tcrit = stats.t.ppf(0.975, dfw)
    diff = m1 - m2

    t, p = stats.ttest_ind(a, b, equal_var=False)

    return {
        "n1": n1,
        "n2": n2,
        "mean_diff": diff,
        "ci_lo": diff - tcrit * se,
        "ci_hi": diff + tcrit * se,
        "cohens_d": cohens_d,
        "hedges_g": hedges_g,
        "hedges_g_ci_lo": hedges_g - 1.96 * se_g,
        "hedges_g_ci_hi": hedges_g + 1.96 * se_g,
        "hedges_g_se": se_g,
        "t": t,
        "p": p,
        "df": dfw,
    }


def tost_equivalence(a, b, low: float, high: float) -> dict:
    """Two One-Sided Tests (TOST) for equivalence (Schuirmann 1987), on the
    raw mean difference a-b, using Welch's (unequal-variance) standard error
    and Satterthwaite df -- same machinery as welch_stats, different null.

    Standard significance testing can only fail to reject "difference=0";
    it can never conclude "no meaningful difference." TOST instead tests
    two one-sided hypotheses against a prespecified equivalence margin
    [low, high] (both typically negative/positive of the same magnitude,
    but passed as explicit bounds to allow asymmetric margins):
      Test 1: H0: (mean(a)-mean(b)) <= low   vs  Ha: > low
      Test 2: H0: (mean(a)-mean(b)) >= high  vs  Ha: < high
    Equivalence (a and b are statistically indistinguishable at the
    prespecified margin) is concluded only if BOTH one-sided tests reject,
    i.e. p_tost = max(p1, p2) < alpha. This is mathematically equivalent to
    checking whether the (1-2*alpha)*100% CI for the mean difference falls
    entirely within [low, high].

    The margin itself is not derived from the data being tested -- it must
    be prespecified from outside knowledge (e.g. a fraction of a known
    effect size, or a conventional threshold) and reported explicitly,
    since the equivalence conclusion is a direct function of that choice.
    """
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    n1, n2 = len(a), len(b)
    m1, m2 = a.mean(), b.mean()
    s1, s2 = a.std(ddof=1), b.std(ddof=1)
    diff = m1 - m2
    se = np.sqrt(s1**2 / n1 + s2**2 / n2)
    dfw = (s1**2 / n1 + s2**2 / n2) ** 2 / ((s1**2 / n1) ** 2 / (n1 - 1) + (s2**2 / n2) ** 2 / (n2 - 1))

    t1 = (diff - low) / se
    p1 = 1 - stats.t.cdf(t1, dfw)  # one-sided: is diff significantly > low?
    t2 = (diff - high) / se
    p2 = stats.t.cdf(t2, dfw)  # one-sided: is diff significantly < high?
    p_tost = max(p1, p2)

    # 90% CI on the mean difference: TOST at alpha=0.05 per one-sided test
    # is mathematically equivalent to checking whether the (1-2*alpha)=90%
    # CI falls entirely within [low, high] (see docstring above).
    tcrit_90 = stats.t.ppf(0.95, dfw)
    ci90_lo = diff - tcrit_90 * se
    ci90_hi = diff + tcrit_90 * se

    return {
        "n1": n1, "n2": n2,
        "mean_diff": diff, "se": se,
        "ci90_lo": ci90_lo, "ci90_hi": ci90_hi,
        "margin_low": low, "margin_high": high,
        "t1": t1, "p1": p1,
        "t2": t2, "p2": p2,
        "p_tost": p_tost,
        "df": dfw,
        "equivalent_at_alpha05": p_tost < 0.05,
    }
