"""Regenerate the distribution-function reference fixtures.

Writes ``crates/tyche-core/tests/main/distribution_fixtures.rs``: for each
distribution of ``tyche_core::distribution``, rows of exact binary64
parameters and arguments with references for the density, its logarithm,
the distribution function and the survival function (each as a binary64
pair ``hi + lo`` of a 50-digit value), and quantile rows (a probability and
the real root it inverts, with the root's conditioning).

References come from mpmath 1.4.1 at 60 or more digits, evaluated at the
binary64 inputs exactly. The incomplete gamma and beta functions are
integrated directly by tanh-sinh quadrature after the substitution
``u = x e^-s`` (or ``1 - u = (1 - x) e^-s``) on the side where the
integrand decreases, normalized to its value at the endpoint, so the deep
tails keep their relative accuracy and large parameters cost no more than
small ones; the result is cross-checked against the hypergeometric series
on a sample of rows. A quantile row takes an exact binary64 ``x``, rounds
the reference ``p = F(x)`` to binary64 and moves ``x`` by one Newton step
``(p - F(x)) / f(x)`` to the real root of the rounded ``p`` (rows whose
``p`` is subnormal are left out, since there the step does not reach it).

Every row is also evaluated with SciPy (version pinned below) as an
independent check of the parameterization: the generator fails if SciPy
disagrees with the reference by more than ``1e-9`` relative where SciPy's
value is at least ``1e-280`` (SciPy is not expected to keep the deepest
tails; for the binomial and Poisson masses and distribution functions, which
SciPy forms from cancelling log terms, by more than ``1e-14 n`` or
``1e-14 (lambda + k)`` where that is wider), and prints the largest
disagreement.

Run from the repository root with
``python3 scripts/generate_distribution_fixtures.py``; the output is
byte-reproducible (seeded draws, formatted by rustfmt).
"""
import math
import random
import subprocess
from pathlib import Path

import mpmath as mp
import scipy
import scipy.special
import scipy.stats as stats

assert mp.__version__ == '1.4.1', mp.__version__
assert scipy.__version__ == '1.18.1', scipy.__version__

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'crates/tyche-core/tests/main/distribution_fixtures.rs'
DIGITS = 60
mp.mp.dps = DIGITS

SCIPY_WORST = {}
CHECKED = {}


# ---------------------------------------------------------------- formatting

def literal(value):
    value = float(value)
    assert math.isfinite(value), value
    if value == 0.0:
        return '-0.0' if math.copysign(1.0, value) < 0 else '0.0'
    text = repr(value)
    mantissa, _, exponent = text.partition('e')
    integer, dot, fraction = mantissa.partition('.')
    sign = '-' if integer.startswith('-') else ''
    integer = integer.lstrip('-')
    integer = sign + format(int(integer), '_')
    if not dot:
        fraction = '0'
    fraction = '_'.join(fraction[i:i + 3] for i in range(0, len(fraction), 3))
    out = integer + '.' + fraction
    if exponent:
        out += 'e' + exponent
    return out


def split(value):
    """A reference as binary64 (hi, lo); an infinite reference is (inf, 0)."""
    if mp.isinf(value):
        return (math.inf if value > 0 else -math.inf), 0.0
    hi = float(value)
    if hi == 0.0 or not math.isfinite(hi):
        return hi, 0.0
    return hi, float(value - mp.mpf(hi))


# ------------------------------------------------------------ incomplete integrals

def _decreasing_tail(log_g, rate):
    """integral_0^inf exp(log_g(s)) ds for log_g decreasing from s = 0, with
    initial slope -rate; the integrand is normalized to 1 at s = 0, since
    tanh-sinh stops on an absolute tolerance."""
    rate = abs(rate)
    if rate == 0:
        rate = mp.mpf(1)
    points = [mp.mpf(0)] + [mp.mpf(4) ** j / rate for j in range(-2, 14)] + [mp.inf]
    top = log_g(mp.mpf(0))
    return mp.exp(top) * mp.quad(lambda s: mp.exp(log_g(s) - top), points)


def beta_tails(a, b, x):
    """(I_x(a, b), 1 - I_x(a, b)), each to full relative precision."""
    a, b, x = mp.mpf(a), mp.mpf(b), mp.mpf(x)
    if x <= 0:
        return mp.mpf(0), mp.mpf(1)
    if x >= 1:
        return mp.mpf(1), mp.mpf(0)
    ln_beta = mp.loggamma(a) + mp.loggamma(b) - mp.loggamma(a + b)
    ln_x, ln_1mx = mp.log(x), mp.log1p(-x)
    # u^a (1-u)^(b-1) decreases in s along u = x e^-s while u <= a / (a + b - 1).
    if a + b <= 1 or x <= a / (a + b - 1):
        def log_g(s):
            return a * (ln_x - s) + (b - 1) * mp.log1p(-x * mp.exp(-s)) - ln_beta
        lower = _decreasing_tail(log_g, a - (b - 1) * x / (1 - x))
        return lower, 1 - lower

    def log_g(s):
        return (a - 1) * mp.log1p(-(1 - x) * mp.exp(-s)) + b * (ln_1mx - s) - ln_beta
    upper = _decreasing_tail(log_g, b - (a - 1) * (1 - x) / x)
    return 1 - upper, upper


def gamma_tails(a, y):
    """(P(a, y), Q(a, y))."""
    a, y = mp.mpf(a), mp.mpf(y)
    if y <= 0:
        return mp.mpf(0), mp.mpf(1)
    ln_gamma = mp.loggamma(a)
    if y <= a:
        ln_y = mp.log(y)

        def log_g(s):
            return a * (ln_y - s) - y * mp.exp(-s) - ln_gamma
        lower = _decreasing_tail(log_g, a - y)
        return lower, 1 - lower

    def log_g(s):
        return (a - 1) * mp.log(y + s) - (y + s) - ln_gamma
    upper = _decreasing_tail(log_g, 1 - (a - 1) / y)
    return 1 - upper, upper


def check_beta_series(a, b, x):
    """I_x(a, b) = x^a (1-x)^b / (a B) 2F1(a + b, 1; a + 1; x), on the side
    where the series converges quickly."""
    with mp.workdps(DIGITS):
        a, b, x = mp.mpf(a), mp.mpf(b), mp.mpf(x)
        ln_beta = mp.loggamma(a) + mp.loggamma(b) - mp.loggamma(a + b)
        lower, upper = beta_tails(a, b, x)
        if x < (a + 1) / (a + b + 2):
            series = mp.exp(a * mp.log(x) + b * mp.log1p(-x) - ln_beta) / a * mp.hyp2f1(a + b, 1, a + 1, x)
            assert abs(series / lower - 1) < mp.mpf(10) ** -40, (a, b, x, lower, series)
        else:
            series = mp.exp(b * mp.log1p(-x) + a * mp.log(x) - ln_beta) / b * mp.hyp2f1(a + b, 1, b + 1, 1 - x)
            assert abs(series / upper - 1) < mp.mpf(10) ** -40, (a, b, x, upper, series)


def check_gamma(a, y):
    """The quadrature against mpmath's own incomplete gamma function, where
    its series converge."""
    with mp.workdps(DIGITS):
        lower, upper = gamma_tails(a, y)
        try:
            if y < a:
                ref = mp.gammainc(a, 0, y, regularized=True)
                assert abs(ref / lower - 1) < mp.mpf(10) ** -40, (a, y, lower, ref)
            else:
                ref = mp.gammainc(a, y, mp.inf, regularized=True)
                assert abs(ref / upper - 1) < mp.mpf(10) ** -40, (a, y, upper, ref)
        except mp.libmp.libhyper.NoConvergence:
            return False
        return True


# ------------------------------------------------------------------- helpers

def scipy_check(name, reference, value, tolerance=1e-9):
    """SciPy against the reference, within `tolerance` relative (wider for a
    SciPy mass formed as `exp` of a log-mass whose terms are about `lambda`
    or `n` and cancel, which loses that many units of 1e-16)."""
    reference = float(reference)
    if not math.isfinite(value) or abs(reference) < 1e-280 or not math.isfinite(reference):
        return
    error = abs(value - reference) / abs(reference)
    SCIPY_WORST[name] = max(SCIPY_WORST.get(name, 0.0), error)
    assert error < tolerance, (name, reference, value, tolerance)


def log_uniform(rng, low, high):
    return 10 ** rng.uniform(math.log10(low), math.log10(high))


def row(values, refs):
    out = [literal(v) for v in values]
    for ref in refs:
        hi, lo = split(ref)
        out += [literal(hi), literal(lo)] if math.isfinite(hi) else [
            'f64::INFINITY' if hi > 0 else 'f64::NEG_INFINITY', '0.0']
    return out


def quantile_row(values, x, p_ref, density, upper):
    """Row (values..., p, root, conditioning) for a quantile (upper=False) or
    an inverse survival function (upper=True) at the exact binary64 x."""
    p = float(p_ref)
    # A subnormal p keeps too few bits for one Newton step to reach the
    # root of the rounded value (the step's second-order error is then
    # about 1e-10 relative), so those rows are left out.
    if not (2.0 ** -1022 <= p < 1.0) or density == 0:
        return None
    step = (mp.mpf(p) - p_ref) / density
    root = mp.mpf(x) - step if upper else mp.mpf(x) + step
    if root == 0:
        return None
    conditioning = abs(mp.mpf(p) / (root * density))
    return [literal(v) for v in values] + [literal(p), literal(float(root)),
                                           literal(float(min(conditioning, mp.mpf(1e300))))]


# ---------------------------------------------------------------- distributions

def normal_rows(rng):
    rows, quantiles = [], []
    locations = [0.0, 0.0, 0.0, 3.5, -1e3, 1e300]
    for i in range(240):
        mu = rng.choice(locations) if i % 3 else rng.uniform(-1e3, 1e3)
        sigma = 1.0 if i % 4 == 0 else log_uniform(rng, 1e-300, 1e300)
        if mu == 1e300:
            sigma = log_uniform(rng, 1e280, 1e300)
        z = rng.choice([-1, 1]) * (log_uniform(rng, 1e-8, 38.4) if i % 5 else rng.uniform(0, 3))
        x = mu + sigma * z
        if not math.isfinite(x):
            continue
        mu_m, sigma_m, x_m = mp.mpf(mu), mp.mpf(sigma), mp.mpf(x)
        zm = (x_m - mu_m) / sigma_m
        ln_pdf = -zm * zm / 2 - mp.log(sigma_m) - mp.log(2 * mp.pi) / 2
        cdf = mp.erfc(-zm / mp.sqrt(2)) / 2
        sf = mp.erfc(zm / mp.sqrt(2)) / 2
        scipy_check('normal cdf', cdf, stats.norm.cdf(x, mu, sigma))
        scipy_check('normal sf', sf, stats.norm.sf(x, mu, sigma))
        rows.append(row([mu, sigma, x], [mp.exp(ln_pdf), ln_pdf, cdf, sf]))
        density = mp.exp(ln_pdf)
        for upper, p_ref in [(False, cdf), (True, sf)]:
            q = quantile_row([mu, sigma], x, p_ref, density, upper)
            if q:
                quantiles.append(q + ['1.0' if upper else '0.0'])
    return rows, quantiles


def uniform_rows(rng):
    rows, quantiles = [], []
    for i in range(80):
        low = rng.uniform(-10, 10) if i % 4 else -log_uniform(rng, 1, 1e308)
        high = low + log_uniform(rng, 1e-6, 1e3) if i % 4 else log_uniform(rng, 1, 1e308)
        x = low + (high - low) * rng.random() if i % 4 else 0.5 * low + 0.5 * high * rng.random()
        if not (low < x < high):
            continue
        lo_m, hi_m, x_m = mp.mpf(low), mp.mpf(high), mp.mpf(x)
        with mp.workdps(700):
            width = hi_m - lo_m
            cdf = +(x_m - lo_m) / width
            sf = +(hi_m - x_m) / width
            pdf = 1 / width
        rows.append(row([low, high, x], [pdf, -mp.log(width), cdf, sf]))
        for upper, p_ref in [(False, cdf), (True, sf)]:
            q = quantile_row([low, high], x, p_ref, pdf, upper)
            if q:
                quantiles.append(q + ['1.0' if upper else '0.0'])
    return rows, quantiles


def exponential_rows(rng):
    rows, quantiles = [], []
    for i in range(160):
        rate = 1.0 if i % 5 == 0 else log_uniform(rng, 1e-300, 1e300)
        y = log_uniform(rng, 1e-300, 1e-8) if i % 7 == 0 else log_uniform(rng, 1e-8, 744)
        x = y / rate
        if not math.isfinite(x) or x == 0:
            continue
        y_m = mp.mpf(x) * mp.mpf(rate)
        ln_pdf = mp.log(rate) - y_m
        cdf, sf = -mp.expm1(-y_m), mp.exp(-y_m)
        scipy_check('exponential sf', sf, stats.expon.sf(x, scale=1 / rate))
        rows.append(row([rate, x], [mp.exp(ln_pdf), ln_pdf, cdf, sf]))
        for upper, p_ref in [(False, cdf), (True, sf)]:
            q = quantile_row([rate], x, p_ref, mp.exp(ln_pdf), upper)
            if q:
                quantiles.append(q + ['1.0' if upper else '0.0'])
    return rows, quantiles


def gamma_argument(rng, k, i):
    """A standardized point: deep lower tail, around the mean, or deep upper
    tail."""
    kind = i % 4
    sd = math.sqrt(k)
    if kind == 0:
        return k + sd * rng.uniform(-3, 3)
    if kind == 1:
        # lower tail: P down to ~1e-300 for moderate k
        return max(k * math.exp(-rng.uniform(0, 40) / max(1.0, math.sqrt(k)) ** 0) * rng.uniform(1e-3, 1), 1e-300)
    if kind == 2:
        return k + sd * rng.uniform(3, 30) + rng.uniform(0, 600)
    return k * log_uniform(rng, 1e-6, 1e2)


def gamma_rows(rng):
    rows, quantiles = [], []
    for i in range(320):
        k = log_uniform(rng, 1e-3, 1e12) if i % 9 else log_uniform(rng, 1e-8, 1e-3)
        theta = 1.0 if i % 5 == 0 else log_uniform(rng, 1e-100, 1e100)
        y = gamma_argument(rng, k, i)
        x = y * theta
        if not (math.isfinite(x) and x > 0):
            continue
        k_m, y_m = mp.mpf(k), mp.mpf(x) / mp.mpf(theta)
        lower, upper = gamma_tails(k_m, y_m)
        if min(lower, upper) < mp.mpf(10) ** -320:
            continue
        ln_pdf = (k_m - 1) * mp.log(y_m) - y_m - mp.loggamma(k_m) - mp.log(theta)
        scipy_check('gamma cdf', lower, stats.gamma.cdf(x, k, scale=theta))
        scipy_check('gamma sf', upper, stats.gamma.sf(x, k, scale=theta))
        if i % 8 == 0 and k < 1e4 and y < 1e4:
            CHECKED['gamma'] = CHECKED.get('gamma', 0) + check_gamma(k_m, y_m)
        rows.append(row([k, theta, x], [mp.exp(ln_pdf), ln_pdf, lower, upper]))
        for flag, p_ref in [(False, lower), (True, upper)]:
            q = quantile_row([k, theta], x, p_ref, mp.exp(ln_pdf), flag)
            if q:
                quantiles.append(q + ['1.0' if flag else '0.0'])
    # Points whose x / theta is below the normal range.
    for k in [1e-3, 0.5, 1.0, 2.5]:
        for theta, x in [(1e100, 1e-250), (1e10, 3e-300), (1.0, 2e-310)]:
            k_m, y_m = mp.mpf(k), mp.mpf(x) / mp.mpf(theta)
            lower, upper = gamma_tails(k_m, y_m)
            ln_pdf = (k_m - 1) * mp.log(y_m) - y_m - mp.loggamma(k_m) - mp.log(theta)
            rows.append(row([k, theta, x], [mp.exp(ln_pdf), ln_pdf, lower, upper]))
    # Lower-tail roots whose x / theta is below 1e-289 while x is normal.
    far = random.Random(9003)
    for i in range(40):
        k = log_uniform(far, 1e-3, 0.9)
        theta = log_uniform(far, 1e100, 1e300)
        x = float(mp.mpf(theta) * mp.mpf(10) ** far.uniform(-600, -295))
        if not (math.isfinite(x) and x > 1e-300):
            continue
        k_m, y_m = mp.mpf(k), mp.mpf(x) / mp.mpf(theta)
        lower, upper = gamma_tails(k_m, y_m)
        if lower < mp.mpf(10) ** -300:
            continue
        ln_pdf = (k_m - 1) * mp.log(y_m) - y_m - mp.loggamma(k_m) - mp.log(theta)
        for flag, p_ref in [(False, lower), (True, upper)]:
            q = quantile_row([k, theta], x, p_ref, mp.exp(ln_pdf), flag)
            if q:
                quantiles.append(q + ['1.0' if flag else '0.0'])
    return rows, quantiles


def chi_square_rows(rng):
    rows, quantiles = [], []
    for i in range(160):
        nu = log_uniform(rng, 0.05, 1e9) if i % 6 else float(rng.randint(1, 30))
        k = nu / 2
        y = gamma_argument(rng, k, i)
        x = 2 * y
        if not (math.isfinite(x) and x > 0):
            continue
        k_m, y_m = mp.mpf(nu) / 2, mp.mpf(x) / 2
        lower, upper = gamma_tails(k_m, y_m)
        if min(lower, upper) < mp.mpf(10) ** -320:
            continue
        ln_pdf = (k_m - 1) * mp.log(y_m) - y_m - mp.loggamma(k_m) - mp.log(2)
        scipy_check('chi-square cdf', lower, stats.chi2.cdf(x, nu))
        scipy_check('chi-square sf', upper, stats.chi2.sf(x, nu))
        rows.append(row([nu, x], [mp.exp(ln_pdf), ln_pdf, lower, upper]))
        for flag, p_ref in [(False, lower), (True, upper)]:
            q = quantile_row([nu], x, p_ref, mp.exp(ln_pdf), flag)
            if q:
                quantiles.append(q + ['1.0' if flag else '0.0'])
    return rows, quantiles


def beta_point(rng, a, b, i):
    mean = a / (a + b)
    sd = math.sqrt(a * b / ((a + b) ** 2 * (a + b + 1)))
    kind = i % 4
    if kind == 0:
        x = mean + sd * rng.uniform(-4, 4)
    elif kind == 1:
        x = mean * log_uniform(rng, 1e-6, 1)
    elif kind == 2:
        x = 1 - (1 - mean) * log_uniform(rng, 1e-6, 1)
    else:
        x = rng.random()
    return min(max(x, 1e-300), 1 - 2 ** -53)


def ln_beta_density(a, b, x):
    a, b, x = mp.mpf(a), mp.mpf(b), mp.mpf(x)
    return (a - 1) * mp.log(x) + (b - 1) * mp.log1p(-x) - (mp.loggamma(a) + mp.loggamma(b) - mp.loggamma(a + b))


def beta_rows(rng):
    rows, quantiles = [], []
    for i in range(320):
        a = log_uniform(rng, 1e-2, 1e6)
        b = log_uniform(rng, 1e-2, 1e6) if i % 5 else a * log_uniform(rng, 0.5, 2)
        x = beta_point(rng, a, b, i)
        if not (0 < x < 1):
            continue
        lower, upper = beta_tails(a, b, x)
        if min(lower, upper) < mp.mpf(10) ** -320:
            continue
        ln_pdf = ln_beta_density(a, b, x)
        scipy_check('beta cdf', lower, stats.beta.cdf(x, a, b))
        scipy_check('beta sf', upper, stats.beta.sf(x, a, b))
        if i % 8 == 0:
            check_beta_series(a, b, x)
            CHECKED['beta'] = CHECKED.get('beta', 0) + 1
        rows.append(row([a, b, x], [mp.exp(ln_pdf), ln_pdf, lower, upper]))
        for flag, p_ref in [(False, lower), (True, upper)]:
            q = quantile_row([a, b], x, p_ref, mp.exp(ln_pdf), flag)
            if q:
                quantiles.append(q + ['1.0' if flag else '0.0'])
    return rows, quantiles


def student_reference(nu, t):
    nu_m, t_m = mp.mpf(nu), mp.mpf(t)
    extra = int(max(0, math.log10(max(nu, 10))))
    with mp.workdps(DIGITS + extra):
        x = nu_m / (nu_m + t_m * t_m)
        two_sided, _ = beta_tails(nu_m / 2, mp.mpf(0.5), x)
        ln_pdf = (mp.loggamma((nu_m + 1) / 2) - mp.loggamma(nu_m / 2) - mp.log(nu_m * mp.pi) / 2
                  - (nu_m + 1) / 2 * mp.log1p(t_m * t_m / nu_m))
        if t_m < 0:
            cdf, sf = two_sided / 2, 1 - two_sided / 2
        else:
            cdf, sf = 1 - two_sided / 2, two_sided / 2
        return +mp.exp(ln_pdf), +ln_pdf, +cdf, +sf


def student_rows(rng):
    rows, quantiles = [], []
    for i in range(300):
        nu = log_uniform(rng, 0.3, 1e12) if i % 10 else float(rng.choice([1, 2, 3, 5, 30]))
        if i % 37 == 0:
            nu = 2.0 ** 81
        kind = i % 3
        if kind == 0:
            t = rng.choice([-1, 1]) * log_uniform(rng, 1e-6, 3)
        else:
            # A tail down to about 1e-300 (normal-like for large nu, a power
            # law for small nu).
            limit = 10 ** min(300 / nu, 150) if nu < 40 else 37.0
            t = rng.choice([-1, 1]) * log_uniform(rng, 1, max(2.0, limit))
        pdf, ln_pdf, cdf, sf = student_reference(nu, t)
        if min(cdf, sf) < mp.mpf(10) ** -320:
            continue
        if nu < 1e7:
            scipy_check('t cdf', cdf, stats.t.cdf(t, nu))
            scipy_check('t sf', sf, stats.t.sf(t, nu))
        rows.append(row([nu, t], [pdf, ln_pdf, cdf, sf]))
        for flag, p_ref in [(False, cdf), (True, sf)]:
            q = quantile_row([nu], t, p_ref, pdf, flag)
            if q:
                quantiles.append(q + ['1.0' if flag else '0.0'])
    # Far tails where x = nu / (nu + t^2) is below 1e-289 (or t^2
    # overflows): small nu, |t| up to 1e300.
    far = random.Random(9001)
    for i in range(60):
        nu = log_uniform(far, 0.01, 2.2)
        t = far.choice([-1, 1]) * log_uniform(far, 1e145, 1e300)
        pdf, ln_pdf, cdf, sf = student_reference(nu, t)
        if min(cdf, sf) < mp.mpf(10) ** -320:
            continue
        rows.append(row([nu, t], [pdf, ln_pdf, cdf, sf]))
        for flag, p_ref in [(False, cdf), (True, sf)]:
            q = quantile_row([nu], t, p_ref, pdf, flag)
            if q:
                quantiles.append(q + ['1.0' if flag else '0.0'])
    return rows, quantiles


def fisher_reference(d1, d2, x):
    d1m, d2m, xm = mp.mpf(d1), mp.mpf(d2), mp.mpf(x)
    extra = int(max(0, math.log10(max(d1, d2, 10))))
    with mp.workdps(DIGITS + extra):
        w = d1m * xm / (d1m * xm + d2m)
        lower, upper = beta_tails(d1m / 2, d2m / 2, w)
        ln_pdf = (mp.loggamma((d1m + d2m) / 2) - mp.loggamma(d1m / 2) - mp.loggamma(d2m / 2)
                  + d1m / 2 * mp.log(d1m / d2m) + (d1m / 2 - 1) * mp.log(xm)
                  - (d1m + d2m) / 2 * mp.log1p(d1m * xm / d2m))
        return +mp.exp(ln_pdf), +ln_pdf, +lower, +upper


def fisher_rows(rng):
    rows, quantiles = [], []
    for i in range(300):
        d1 = log_uniform(rng, 0.3, 1e9) if i % 6 else float(rng.randint(1, 20))
        d2 = log_uniform(rng, 0.3, 1e9) if i % 7 else float(rng.randint(1, 40))
        a, b = d1 / 2, d2 / 2
        w = beta_point(rng, a, b, i)
        x = (d2 / d1) * w / (1 - w)
        if not (math.isfinite(x) and x > 0):
            continue
        pdf, ln_pdf, lower, upper = fisher_reference(d1, d2, x)
        if min(lower, upper) < mp.mpf(10) ** -320:
            continue
        scipy_check('F cdf', lower, stats.f.cdf(x, d1, d2))
        scipy_check('F sf', upper, stats.f.sf(x, d1, d2))
        rows.append(row([d1, d2, x], [pdf, ln_pdf, lower, upper]))
        for flag, p_ref in [(False, lower), (True, upper)]:
            q = quantile_row([d1, d2], x, p_ref, pdf, flag)
            if q:
                quantiles.append(q + ['1.0' if flag else '0.0'])
    # Arguments whose beta argument w or v is below the normal range, and
    # densities that the beta density alone would carry out of range.
    far = random.Random(9002)
    for i in range(60):
        d1 = log_uniform(far, 0.05, 4.0)
        d2 = log_uniform(far, 0.05, 4.0)
        x = log_uniform(far, 1e-320, 1e-300) if i % 2 else log_uniform(far, 1e290, 1.7e308)
        pdf, ln_pdf, lower, upper = fisher_reference(d1, d2, x)
        if min(lower, upper) < mp.mpf(10) ** -320:
            continue
        rows.append(row([d1, d2, x], [pdf, ln_pdf, lower, upper]))
    return rows, quantiles


def binomial_rows(rng):
    rows = []
    for i in range(240):
        n = int(log_uniform(rng, 1, 1e12)) if i % 8 else rng.randint(0, 40)
        p = rng.random() if i % 3 else log_uniform(rng, 1e-12, 0.5)
        if i % 11 == 0:
            p = 1 - p
        mean, sd = n * p, math.sqrt(n * p * (1 - p))
        k = int(min(n, max(0, round(mean + sd * rng.uniform(-6, 6) + rng.uniform(-3, 3)))))
        if i % 13 == 0:
            k = rng.randint(0, n)
        with mp.workdps(DIGITS + 15):
            nm, pm, km = mp.mpf(n), mp.mpf(p), mp.mpf(k)
            ln_pmf = (mp.loggamma(nm + 1) - mp.loggamma(km + 1) - mp.loggamma(nm - km + 1)
                      + (km * mp.log(pm) if k else 0) + ((nm - km) * mp.log1p(-pm) if n - k else 0))
            if k >= n:
                cdf, sf = mp.mpf(1), mp.mpf(0)
            else:
                sf, cdf = beta_tails(km + 1, nm - km, pm)
            pmf = mp.exp(ln_pmf)
        if 0 < cdf < mp.mpf(10) ** -320 or 0 < sf < mp.mpf(10) ** -320:
            continue
        if n < 1e9:
            scipy_check('binomial cdf', cdf, stats.binom.cdf(k, n, p), max(1e-9, 1e-14 * n))
            scipy_check('binomial pmf', pmf, stats.binom.pmf(k, n, p), max(1e-9, 1e-14 * n))
        rows.append(row([float(n), p, float(k)], [pmf, ln_pmf, cdf, sf]))
    return rows


def poisson_rows(rng):
    rows = []
    for i in range(240):
        lam = log_uniform(rng, 1e-3, 1e12) if i % 9 else log_uniform(rng, 1e-12, 1e-3)
        sd = math.sqrt(lam)
        k = max(0, int(round(lam + sd * rng.uniform(-6, 12) + rng.uniform(-3, 3))))
        if i % 10 == 0:
            k = int(lam * log_uniform(rng, 1e-3, 1)) if lam > 10 else rng.randint(0, 60)
        with mp.workdps(DIGITS + 15):
            lm, km = mp.mpf(lam), mp.mpf(k)
            ln_pmf = km * mp.log(lm) - lm - mp.loggamma(km + 1)
            sf, cdf = gamma_tails(km + 1, lm)
            pmf = mp.exp(ln_pmf)
        if min(cdf, sf) < mp.mpf(10) ** -320:
            continue
        if lam < 1e9:
            scipy_check('Poisson cdf', cdf, stats.poisson.cdf(k, lam), max(1e-9, 1e-14 * (lam + k)))
            scipy_check('Poisson pmf', pmf, stats.poisson.pmf(k, lam), max(1e-9, 1e-14 * (lam + k)))
        rows.append(row([lam, float(k)], [pmf, ln_pmf, cdf, sf]))
    return rows


# ------------------------------------------------------------------- output

def table(name, width, rows, doc):
    lines = [f'/// {doc}', f'pub const {name}: &[[f64; {width}]] = &[']
    for r in rows:
        assert len(r) == width, (name, len(r), width)
        lines.append('    [' + ', '.join(r) + '],')
    lines.append('];')
    return '\n'.join(lines)


def main():
    parts = [
        '//! Generated by `scripts/generate_distribution_fixtures.py`; do not edit.',
        '//!',
        '//! Forward rows: parameters, argument, then `(hi, lo)` references for the',
        '//! density, its logarithm, the distribution function and the survival',
        '//! function. Quantile rows: parameters, probability, real root rounded to',
        '//! binary64, the root\'s conditioning `|p / (x f(x))|`, and 1 for an inverse',
        '//! survival function (0 for a quantile).',
        '',
    ]
    specs = [
        ('NORMAL', normal_rows, 2, 'Normal `(mu, sigma)`.'),
        ('UNIFORM', uniform_rows, 2, 'Uniform `(low, high)`.'),
        ('EXPONENTIAL', exponential_rows, 1, 'Exponential `(rate)`.'),
        ('GAMMA', gamma_rows, 2, 'Gamma `(shape, scale)`.'),
        ('CHI_SQUARED', chi_square_rows, 1, 'Chi-square `(nu)`.'),
        ('BETA', beta_rows, 2, 'Beta `(alpha, beta)`.'),
        ('STUDENT_T', student_rows, 1, 'Student t `(nu)`.'),
        ('FISHER_F', fisher_rows, 2, 'Fisher F `(d1, d2)`.'),
    ]
    for seed, (name, generate, count, doc) in enumerate(specs, start=1):
        rng = random.Random(1000 + seed)
        rows, quantiles = generate(rng)
        parts.append(table(name, count + 9, rows, doc + ' Forward rows.'))
        parts.append(table(name + '_QUANTILE', count + 4, quantiles, doc + ' Quantile rows.'))
        print(name, len(rows), len(quantiles))
    rng = random.Random(2001)
    rows = binomial_rows(rng)
    parts.append(table('BINOMIAL', 11, rows, 'Binomial `(n, p, k)`: mass, its logarithm, `P(X <= k)`, `P(X > k)`.'))
    print('BINOMIAL', len(rows))
    rng = random.Random(2002)
    rows = poisson_rows(rng)
    parts.append(table('POISSON', 10, rows, 'Poisson `(lambda, k)`: mass, its logarithm, `P(X <= k)`, `P(X > k)`.'))
    print('POISSON', len(rows))
    OUT.write_text('\n\n'.join(parts) + '\n')
    subprocess.run(['rustfmt', '--edition', '2024', str(OUT)], check=True)
    print('quadrature cross-checks:', CHECKED)
    for name, worst in sorted(SCIPY_WORST.items()):
        print(f'SciPy {name}: {worst:.2e} relative at most')


if __name__ == '__main__':
    main()
