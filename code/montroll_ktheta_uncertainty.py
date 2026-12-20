import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

M = 10000
d = pd.read_csv("data/v79_spheroid_data.csv")
t = d.t.values - d.t.values[0]
V = d.V.values / d.V.values.max()
V0, VMAX = float(V[0]), float(d.V.max())
mon = lambda tt, k, C, th: C * (1 + ((C / V0) ** th - 1) * np.exp(-th * k * tt)) ** (-1 / th)
mon_kap = lambda tt, kap, C, th: mon(tt, kap / th, C, th)

def dai_luong(k, C, th):
    A = (C / V0) ** th - 1
    return np.log(A / th) / (th * k), np.log(A / (0.9 ** -th - 1)) / (th * k), C * VMAX

rows = []
for ten, f, p0, doi in [("(k, C, theta)", mon, [0.5, 1, 0.5], lambda s: s),
                        ("(k*theta, C, theta)", mon_kap, [0.15, 1, 0.5], lambda s: (s[0] / s[2], s[1], s[2]))]:
    p, cov = curve_fit(f, t, V, p0=p0, maxfev=20000)
    R0 = np.sum((V - f(t, *p)) ** 2)
    se = np.sqrt(np.diag(cov))
    S = np.random.default_rng(0).multivariate_normal(p, cov, M)
    S = S[(S > 0).all(1)]
    R = np.array([np.sum((V - f(t, *s)) ** 2) for s in S]) / R0
    Q = np.array([dai_luong(*doi(s)) for s in S])
    lo, hi = np.quantile(Q, [0.025, 0.975], axis=0)
    print(f"{ten}: tham so {np.round(p, 4)}, SE tuong doi {np.round(se / p, 3)}")
    print(f"   RSS > 2 lan: {100 * np.mean(R > 2):.1f}%, > 10 lan: {100 * np.mean(R > 10):.1f}%")
    for j, nm in enumerate(["t_uon", "t90", "C_raw"]):
        print(f"   {nm}: {dai_luong(*doi(p))[j]:.2f}  [{lo[j]:.2f}; {hi[j]:.2f}]")
        rows.append(dict(tham_so_hoa=ten, dai_luong=nm, uoc_luong=dai_luong(*doi(p))[j], q025=lo[j], q975=hi[j],
                         rss_gt2=np.mean(R > 2)))
pd.DataFrame(rows).to_csv("results/uncertainty/montroll_ktheta.csv", index=False)
