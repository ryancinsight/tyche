"""Run cargo run -q --locked --release -p tyche-core --example bulk_reference -- samples | python3 scripts/check_bulk.py"""
from math import comb
import sys

import numpy as np
import scipy
from scipy import stats

N = 1_000_000
laws = {
    "box_single": stats.norm(), "box_pair": stats.norm(), "zig_normal": stats.norm(),
    "zig_exp": stats.expon(), "inv_exp": stats.expon(), "uniform": stats.uniform(-3, 10),
    "gamma": stats.gamma(2.5, scale=1.75), "gamma_small": stats.gamma(.35, scale=2),
    "beta": stats.beta(2, 5), "beta_small": stats.beta(.3, .7),
    "student": stats.t(16), "chi": stats.chi2(5),
}


def check(name, law, x):
    assert len(x) == N and np.isfinite(x).all()
    lo, hi = law.support()
    assert x.min() >= lo and x.max() <= hi
    mu, var, g = map(float, law.stats(moments="mvs"))
    # Asymptotic standard errors from the influence functions of variance
    # and skewness, using the reference law's first six raw moments.
    raw = [1.] + [float(law.moment(k)) for k in range(1, 7)]
    central = np.array([sum(comb(k, j)*raw[j]*(-mu)**(k-j) for j in range(k+1))
                        / var**(k/2) for k in range(7)])
    psi = [.5*g, -3., -1.5*g, 1.]
    se = np.sqrt(np.array([var, var**2*(central[4]-1), np.convolve(psi, psi) @ central]) / N)
    measured = np.array([x.mean(), x.var(), stats.skew(x)])
    z = (measured-[mu, var, g])/se
    ks = stats.kstest(x, law.cdf, method="asymp")
    lag = np.corrcoef(x[1:], x[:-1])[0, 1]
    print(name, *[f"{v:.9g}" for v in (*measured, *z, ks.statistic, ks.pvalue, lag)], sep=",")
    assert np.abs(z).max() < 6 and ks.statistic < 2.5/np.sqrt(N) and abs(lag) < 6/np.sqrt(N)
    if name in ("zig_normal", "zig_exp"):
        cuts = [3.654152885361009, 4.] if name == "zig_normal" else [7.69711747013105, 9.]
        for cut in cuts:
            for sign in ([1, -1] if name == "zig_normal" else [1]):
                count = np.count_nonzero(sign*x > cut)
                p = law.sf(cut)
                print(f"{name} sign={sign} cut={cut} count={count} expected={p*N:.3f}", file=sys.stderr)
                assert abs(count-N*p) < 6*np.sqrt(N*p*(1-p))


print(f"numpy={np.__version__} scipy={scipy.__version__} n={N}", file=sys.stderr)
print("case,mean,variance,skew,z_mean,z_var,z_skew,ks_d,ks_p,lag1")
for case, dist in laws.items():
    check(case, dist, np.frombuffer(sys.stdin.buffer.read(8*N), dtype="<f8"))
assert not sys.stdin.buffer.read(1)
