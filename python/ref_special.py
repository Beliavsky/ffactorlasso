"""scipy reference values for the special functions of fl_special (data/special).

Run from the repository root:  python python/ref_special.py
"""
import numpy as np
import scipy.integrate as si
import scipy.optimize as so
import scipy.special as sp
import scipy.stats as st

out = 'data/special/'


def w(name, a):
    a = np.atleast_2d(np.asarray(a, float))
    with open(out + name + '.txt', 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for r in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf') if np.isinf(v)
                             else repr(float(v)) for v in r) + '\n')


p = np.array([1e-300, 1e-20, 1e-8, 0.001, 0.02, 0.3, 0.5, 0.7, 0.975, 0.999999, 1 - 1e-12])
w('norm', np.vstack([p, st.norm.ppf(p), st.norm.isf(p)]))
x = np.array([-40, -8, -1, 0, 0.5, 3, 9, 38.0])
w('normcdf', np.vstack([x, st.norm.cdf(x), st.norm.sf(x), st.norm.pdf(x), st.norm.logpdf(x)]))
rows = []
for df in (1, 2, 3, 7.5, 40):
    for q in (1e-6, 0.025, 0.5, 0.95, 0.999):
        xq = st.chi2.ppf(q, df)
        rows.append([df, q, xq, st.chi2.cdf(xq * 1.1, df), st.chi.cdf(np.sqrt(xq), df),
                     st.chi.sf(np.sqrt(xq) * 1.2, df)])
w('chi', rows)
w('halflog', np.vstack([[0.1, 0.5, 0.9], st.halfnorm.ppf([0.1, 0.5, 0.9], scale=2.0),
                        st.halfnorm.cdf([0.3, 1.0, 5.0], scale=2.0), st.halfnorm.logpdf([0.3, 1.0, 5.0], scale=2.0),
                        st.lognorm.ppf([0.1, 0.5, 0.9], s=0.7, scale=1.5),
                        st.lognorm.cdf([0.3, 1.0, 5.0], s=0.7, scale=1.5),
                        st.lognorm.logpdf([0.3, 1.0, 5.0], s=0.7, scale=1.5)]))
w('misc', [so.brentq(lambda t: np.cos(t) - t, 0, 1, xtol=1e-14),
           so.minimize_scalar(lambda u: (u - 0.3) ** 2 + 0.1 * np.sin(9 * u), bounds=(1e-10, 1 - 1e-10),
                              method='bounded', options={'xatol': 2e-12, 'maxiter': 200}).x,
           si.quad(lambda t: np.exp(-t * t) * np.cos(3 * t), -1, 2, epsabs=1e-13, epsrel=1e-13)[0],
           si.quad(lambda t: 1 / (1 + t * t), 0, np.inf, weight='cos', wvar=1.0)[0],
           si.quad(lambda t: (1 + 4 * t * t) ** -0.25 / np.sqrt(1 + t), 0, np.inf, weight='sin', wvar=2.0,
                   epsabs=2e-9, limit=250, limlst=250)[0],
           sp.logsumexp([-1000.0, -1001.0, -999.5])])
xg, wg = np.polynomial.legendre.leggauss(24)
w('leggauss', np.vstack([xg, wg]))
print('wrote data/special')
