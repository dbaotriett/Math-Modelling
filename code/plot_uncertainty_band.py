import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "custom", "mathtext.rm": "Times New Roman",
    "mathtext.it": "Times New Roman:italic", "mathtext.bf": "Times New Roman:bold",
    "mathtext.fallback": "stix", "font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "lines.linewidth": 1.2,
    "legend.frameon": False, "axes.formatter.use_locale": False, "pdf.fonttype": 42,
    "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})
M = 10000
d = pd.read_csv("data/v79_spheroid_data.csv")
t = d.t.values - d.t.values[0]
V = d.V.values / d.V.values.max()
V0 = float(V[0])
log = lambda tt, k, C: C / (1 + (C / V0 - 1) * np.exp(-k * tt))
gom = lambda tt, k, C: C * np.exp(np.log(V0 / C) * np.exp(-k * tt))
mon_kap = lambda tt, kap, C, th: C * (1 + ((C / V0) ** th - 1) * np.exp(-kap * tt)) ** (-1 / th)
tg = np.linspace(0, t.max(), 400)
phay = mticker.FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",").replace("-", "−"))

fig, axs = plt.subplots(1, 3, figsize=(5.9, 2.1), sharey=True)
rows = []
for n_, (ax, (nm, f, p0)) in enumerate(zip(axs, [("Logistic", log, [0.3, 1]), ("Gompertz", gom, [0.1, 1]),
                                                  ("Montroll", mon_kap, [0.15, 1, 0.5])])):
    p, cov = curve_fit(f, t, V, p0=p0, maxfev=20000)
    S = np.random.default_rng(0).multivariate_normal(p, cov, M)
    S = S[(S > 0).all(1)]
    Y = np.array([f(tg, *s) for s in S])
    lo, hi = np.quantile(Y, [0.025, 0.975], axis=0)
    Yd = np.array([f(t, *s) for s in S])
    ylo, yhi = np.quantile(Yd, [0.025, 0.975], axis=0)
    w = hi - lo
    rows.append(dict(mo_hinh=nm, do_rong_tb=w.mean(), do_rong_max=w.max(), t_max=tg[w.argmax()],
                     do_rong_cuoi=w[-1], ti_le_diem_trong_dai=np.mean((V >= ylo) & (V <= yhi))))
    ax.fill_between(tg, lo, hi, color="#0000FF", alpha=0.25, lw=0, label="Dải bất định 95%")
    ax.plot(tg, f(tg, *p), color="#0000FF", label="Nghiệm NLS")
    ax.plot(t, V, ls="none", marker="o", ms=2.6, mfc="white", mec="k", mew=0.5, label="Dữ liệu")
    ax.set_xlabel(r"Thời gian $t$ (ngày)")
    ax.set_title(nm, fontsize=9)
    ax.set_title(f"({'abc'[n_]})", loc="left", fontsize=9, fontweight="bold", pad=3)
    ax.xaxis.set_major_formatter(phay)
    ax.yaxis.set_major_formatter(phay)
axs[0].set_ylabel(r"Thể tích chuẩn hóa $V$")
fig.tight_layout(w_pad=0.6)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 0.0))
for ext in ("pdf", "png"):
    fig.savefig(f"docs/figures/report/h8_dai_bat_dinh.{ext}")
B = pd.DataFrame(rows)
B.to_csv("results/uncertainty/dai_bat_dinh_nls.csv", index=False)
print(B.round(4).to_string(index=False))
