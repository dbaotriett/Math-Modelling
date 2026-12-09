import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

d = pd.read_csv("data/v79_spheroid_data.csv")
t = d.t.values - d.t.values[0]
V = d.V.values / d.V.values.max()
V0 = float(V[0])
mon = lambda tt, k, C, th: C * (1 + ((C / V0) ** th - 1) * np.exp(-th * k * tt)) ** (-1 / th)
p, cov = curve_fit(mon, t, V, p0=[0.5, 1, 0.5], maxfev=20000)
S = np.random.default_rng(0).multivariate_normal(p, cov, 4000)
S = S[(S > 0).all(1)]
phay = mticker.FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",").replace("-", "−"))
def elip95(ax, mu, cov2, **kw):

    import numpy as _np
    w, v = _np.linalg.eigh(cov2)
    goc = _np.linspace(0, 2 * _np.pi, 300)
    duong = (v @ _np.diag(_np.sqrt(5.991 * _np.maximum(w, 0))) @ _np.vstack([_np.cos(goc), _np.sin(goc)]))
    ax.plot(mu[0] + duong[0], mu[1] + duong[1], **kw)

CAP = [(0, 1, "k", "C"), (0, 2, "k", r"\theta"), (1, 2, "C", r"\theta")]
print("tuong quan:", np.round(np.corrcoef(S.T), 3).tolist())

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "STIXGeneral"],
    "mathtext.fontset": "custom", "mathtext.rm": "Times New Roman",
    "mathtext.it": "Times New Roman:italic", "mathtext.fallback": "stix",
    "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.linewidth": 0.6, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "legend.frameon": False, "legend.fontsize": 8,
    "pdf.fonttype": 42, "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.02})
fig, axs = plt.subplots(1, 3, figsize=(5.9, 1.95))
for n, (ax, (i, j, xi, yj)) in enumerate(zip(axs, CAP)):
    ax.scatter(S[:, i], S[:, j], s=1.5, color="#0000FF", alpha=0.3, lw=0, label="Bộ tham số sinh ra")
    elip95(ax, p[[i, j]], cov[np.ix_([i, j], [i, j])], color="k", lw=1.0, label="Elip tin cậy 95%")
    ax.plot(p[i], p[j], "x", color="#FF0000", ms=6, mew=1.5, label="Ước lượng NLS")
    ax.set(xlabel=f"${xi}$", ylabel=f"${yj}$")
    ax.xaxis.set_major_formatter(phay)
    ax.yaxis.set_major_formatter(phay)
    ax.set_title(f"({'abc'[n]})", loc="left", fontsize=9, fontweight="bold", pad=3)
fig.tight_layout(w_pad=0.8)
h, l = axs[0].get_legend_handles_labels()
leg = fig.legend(h, l, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 0.0))
leg.legend_handles[0].set_sizes([15])
leg.legend_handles[0].set_alpha(1)
for ext in ("pdf", "png"):
    fig.savefig(f"bao_cao/figures/h9_phan_tan_v7.{ext}")
plt.close(fig)

log = lambda tt, k, C: C / (1 + (C / V0 - 1) * np.exp(-k * tt))
gom = lambda tt, k, C: C * np.exp(np.log(V0 / C) * np.exp(-k * tt))
fig, axs = plt.subplots(1, 2, figsize=(4.2, 1.95))
for n, (ax, (ten, f, p0)) in enumerate(zip(axs, [("Logistic", log, [0.3, 1]), ("Gompertz", gom, [0.1, 1])])):
    pp, cc = curve_fit(f, t, V, p0=p0, maxfev=20000)
    SS = np.random.default_rng(0).multivariate_normal(pp, cc, 4000)
    SS = SS[(SS > 0).all(1)]
    ax.scatter(SS[:, 0], SS[:, 1], s=1.5, color="#0000FF", alpha=0.3, lw=0, label="Bộ tham số sinh ra")
    elip95(ax, pp, cc, color="k", lw=1.0, label="Elip tin cậy 95%")
    ax.plot(pp[0], pp[1], "x", color="#FF0000", ms=6, mew=1.5, label="Ước lượng NLS")
    ax.set(xlabel="$k$", ylabel="$C$")
    ax.xaxis.set_major_formatter(phay)
    ax.yaxis.set_major_formatter(phay)
    ax.set_title(f"({'ab'[n]}) {ten}", loc="left", fontsize=9, fontweight="bold", pad=3)
fig.tight_layout(w_pad=0.8)
h, l = axs[0].get_legend_handles_labels()
leg = fig.legend(h, l, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 0.0))
leg.legend_handles[0].set_sizes([15])
leg.legend_handles[0].set_alpha(1)
for ext in ("pdf", "png"):
    fig.savefig(f"bao_cao/figures/h10_phan_tan_LG_v7.{ext}")
plt.close(fig)

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"], "mathtext.rm": "Arial",
                     "mathtext.it": "Arial:italic", "mathtext.fallback": "stixsans",
                     "font.size": 17, "axes.labelsize": 18, "xtick.labelsize": 15, "ytick.labelsize": 15,
                     "axes.linewidth": 1.0})
for (i, j, xi, yj), ten in zip(CAP, ["kC", "ktheta", "Ctheta"]):
    fig, ax = plt.subplots(figsize=(4.4, 3.6))
    ax.scatter(S[:, i], S[:, j], s=4, color="#0000FF", alpha=0.35, lw=0)
    elip95(ax, p[[i, j]], cov[np.ix_([i, j], [i, j])], color="k", lw=1.8)
    ax.plot(p[i], p[j], "x", color="#FF0000", ms=11, mew=2.5)
    ax.set(xlabel=f"${xi}$", ylabel=f"${yj}$")
    ax.xaxis.set_major_formatter(phay)
    ax.yaxis.set_major_formatter(phay)
    fig.savefig(f"bao_cao/figures/slide/s_pt_{ten}.pdf")
    plt.close(fig)
print("xong")
