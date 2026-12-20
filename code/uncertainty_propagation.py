import sys
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

M = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
d = pd.read_csv("data/v79_spheroid_data.csv")
t = d.t.values - d.t.values[0]
V = d.V.values / d.V.values.max()
V0, VMAX = float(V[0]), float(d.V.max())
gom = lambda tt, k, C: C * np.exp(np.log(V0 / C) * np.exp(-k * tt))
mon = lambda tt, k, C, th: C * (1 + ((C / V0) ** th - 1) * np.exp(-th * k * tt)) ** (-1 / th)

def dai_luong(nm, p):

    if nm == "Gompertz":
        k, C = p
        L = np.log(C / V0)
        return k * L, np.log(L) / k, np.log(L / -np.log(0.9)) / k, C * VMAX
    k, C, th = p
    A = (C / V0) ** th - 1
    tstar = np.log(A / th) / (th * k)
    t90 = np.log(A / (0.9 ** -th - 1)) / (th * k)
    return k * (1 - (V0 / C) ** th), tstar, t90, C * VMAX

rows = []
for nm, f, p0 in [("Gompertz", gom, [0.1, 1]), ("Montroll", mon, [0.5, 1, 0.5])]:
    p, cov = curve_fit(f, t, V, p0=p0, maxfev=20000)
    S = np.random.default_rng(0).multivariate_normal(p, cov, M)
    ok = (S > 0).all(1)
    Q = np.array([dai_luong(nm, s) for s in S[ok]])
    lo, hi = np.quantile(Q, [0.025, 0.975], axis=0)
    print(f"{nm}: loai {100 * (1 - ok.mean()):.1f}% mau co tham so <= 0")
    for j, ten in enumerate(["r0", "t_uon", "t90", "C_raw"]):
        est = dai_luong(nm, p)[j]
        print(f"  {ten:6s} = {est:7.3f}   khoang 95% [{lo[j]:.3f}; {hi[j]:.3f}]")
        rows.append(dict(mo_hinh=nm, dai_luong=ten, uoc_luong=est, q025=lo[j], q975=hi[j], so_mau=int(ok.sum())))
pd.DataFrame(rows).to_csv("results/uncertainty/lan_truyen_bat_dinh.csv", index=False)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "Times New Roman", "mathtext.fontset": "stix", "font.size": 12})
log = lambda tt, k, C: C / (1 + (C / V0 - 1) * np.exp(-k * tt))
tg = np.linspace(0, t.max(), 300)
fig, axs = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
bang = []
for ax, (nm, f, p0) in zip(axs, [("Logistic", log, [0.3, 1]), ("Gompertz", gom, [0.1, 1]),
                                  ("Montroll", mon, [0.5, 1, 0.5])]):
    p, cov = curve_fit(f, t, V, p0=p0, maxfev=20000)
    S = np.random.default_rng(0).multivariate_normal(p, cov, M)
    S = S[(S > 0).all(1)]
    Y = np.array([f(tg, *s) for s in S])
    lo, hi = np.quantile(Y, [0.025, 0.975], axis=0)
    ylo, yhi = np.quantile(np.array([f(t, *s) for s in S]), [0.025, 0.975], axis=0)
    w = hi - lo
    bang.append(dict(mo_hinh=nm, do_rong_tb=w.mean(), do_rong_max=w.max(), t_max=tg[w.argmax()],
                     ti_le_diem_trong_dai=np.mean((V >= ylo) & (V <= yhi))))
    ax.fill_between(tg, lo, hi, color="#0000FF", alpha=0.25, lw=0, label="Dải bất định 95%")
    ax.plot(tg, f(tg, *p), color="#0000FF", lw=2, label="Nghiệm NLS")
    ax.scatter(t, V, s=14, facecolors="none", edgecolors="k", label="Dữ liệu")
    ax.set(xlabel="$t$ (ngày)")
    ax.set_title(f"({'abc'[len(bang) - 1]}) {nm}", loc="left", fontweight="bold")
    ins = ax.inset_axes([0.55, 0.12, 0.42, 0.3])
    ins.plot(tg, w, color="#FF0000", lw=1.5)
    ins.set_title("Độ rộng dải", fontsize=9)
    ins.tick_params(labelsize=8)
axs[0].set_ylabel("Thể tích chuẩn hóa $V$")
axs[0].legend(frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig("results/uncertainty/h_dai_bat_dinh_nls.png", dpi=200)
B = pd.DataFrame(bang)
B.to_csv("results/uncertainty/dai_bat_dinh_nls.csv", index=False)
print(B.round(4).to_string(index=False))
