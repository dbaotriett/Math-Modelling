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
d = pd.read_csv("data/v79_spheroid_data.csv")
t = d.t.values - d.t.values[0]
V = d.V.values / d.V.values.max()
V0 = float(V[0])
log = lambda tt, k, C: C / (1 + (C / V0 - 1) * np.exp(-k * tt))
gom = lambda tt, k, C: C * np.exp(np.log(V0 / C) * np.exp(-k * tt))
mon = lambda tt, k, C, th: C * (1 + ((C / V0) ** th - 1) * np.exp(-th * k * tt)) ** (-1 / th)
tg = np.linspace(0, t.max(), 400)
KIEU = {"k": dict(color="#0000FF", ls="-"), "C": dict(color="#FF0000", ls="--"),
        "theta": dict(color="#000000", ls=":")}
NHAN = {"k": "$S_k$", "C": "$S_C$", "theta": r"$S_\theta$"}
phay = mticker.FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",").replace("-", "−"))

fig, axs = plt.subplots(1, 3, figsize=(5.9, 2.0), sharey=True)
rows = []
for n_, (ax, (nm, f, p0, ten)) in enumerate(zip(axs, [
        ("Logistic", log, [0.3, 1], ["k", "C"]),
        ("Gompertz", gom, [0.1, 1], ["k", "C"]),
        ("Montroll", mon, [0.5, 1, 0.5], ["k", "C", "theta"])])):
    p, _ = curve_fit(f, t, V, p0=p0, maxfev=20000)
    y = f(tg, *p)
    for j, tp in enumerate(ten):
        h = 1e-6 * p[j]
        pp, pm = p.copy(), p.copy()
        pp[j] += h
        pm[j] -= h
        S = p[j] * (f(tg, *pp) - f(tg, *pm)) / (2 * h) / y
        ax.plot(tg, S, label=NHAN[tp], **KIEU[tp])
        i = np.abs(S).argmax()
        rows.append(dict(mo_hinh=nm, tham_so=tp, S_max=S[i], t_max=tg[i], S_cuoi=S[-1]))
    ax.axhline(0, color="0.6", lw=0.5)
    ax.set_xlabel(r"Thời gian $t$ (ngày)")
    ax.set_title(nm, fontsize=9)
    ax.set_title(f"({'abc'[n_]})", loc="left", fontsize=9, fontweight="bold", pad=3)
    ax.xaxis.set_major_formatter(phay)
    ax.yaxis.set_major_formatter(phay)
    ax.legend(loc="upper right", handlelength=2.2)
axs[0].set_ylabel("Độ nhạy tương đối")
fig.tight_layout(w_pad=0.6)
for ext in ("pdf", "png"):
    fig.savefig(f"docs/figures/report/h7_do_nhay.{ext}")
B = pd.DataFrame(rows)
B.to_csv("results/uncertainty/do_nhay_3_mo_hinh.csv", index=False)
print(B.round(3).to_string(index=False))
