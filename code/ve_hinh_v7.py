import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "custom", "mathtext.rm": "Times New Roman",
    "mathtext.it": "Times New Roman:italic", "mathtext.fallback": "stix", "font.size": 9,
    "axes.labelsize": 9, "legend.fontsize": 7, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.linewidth": 0.6, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
    "ytick.right": True, "lines.linewidth": 1.0, "legend.frameon": False, "pdf.fonttype": 42,
    "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})
K = "black"
STY = {"Logistic": dict(color="#FF0000", ls="--"), "Gompertz": dict(color="#0000FF", ls="-"),
       "Montroll": dict(color="#000000", ls="-.")}
fmt = mticker.FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",").replace("-", "−"))

C, p0, kL, kG, kM, th = 1.0, 0.01, 0.3, 0.1, 0.3, 0.3
tt = np.linspace(0, 60, 600)
q = np.linspace(1e-4, 1.0, 600)
sol = {"Logistic": C / (1 + (C / p0 - 1) * np.exp(-kL * tt)),
       "Gompertz": C * np.exp(np.log(p0 / C) * np.exp(-kG * tt)),
       "Montroll": C * (1 + ((C / p0) ** th - 1) * np.exp(-th * kM * tt)) ** (-1 / th)}
r = {"Logistic": kL * (1 - q / C), "Gompertz": kG * np.log(C / q), "Montroll": kM * (1 - (q / C) ** th)}
pst = {"Logistic": C / 2, "Gompertz": C / np.e, "Montroll": C * (1 + th) ** (-1 / th)}
rst = {"Logistic": kL * (1 - pst["Logistic"] / C), "Gompertz": kG * np.log(C / pst["Gompertz"]),
       "Montroll": kM * (1 - (pst["Montroll"] / C) ** th)}

fig, ax = plt.subplots(1, 3, figsize=(5.9, 2.0))
for m in STY:
    ax[0].plot(tt, sol[m], label=m, **STY[m])
    ax[1].plot(q, r[m], **STY[m])
    ax[2].plot(q, q * r[m], **STY[m])
    ax[2].plot(pst[m], pst[m] * rst[m], "o", ms=3, mfc="white", mec=STY[m]["color"], mew=0.8)
ax[0].axhline(C, color="0.6", lw=0.5, ls=":")
ax[0].set_xlabel(r"$t$ (ngày)")
ax[0].set_ylabel(r"$V(t)$")
ax[1].set_ylim(0, 0.6)
ax[1].set_xlabel(r"$V$")
ax[1].set_ylabel(r"$r(V)$")
ax[2].set_xlabel(r"$V$")
ax[2].set_ylabel(r"$f(V)$")
ax[0].legend(loc="lower right")
for a, s in zip(ax, "abc"):
    a.xaxis.set_major_formatter(fmt)
    a.yaxis.set_major_formatter(fmt)
    a.set_title(f"({s})", loc="left", fontsize=9, fontweight="bold", pad=3)
fig.tight_layout()
fig.savefig("bao_cao/figures/h0_dinh_tinh_v7.pdf")
fig.savefig("bao_cao/figures/h0_dinh_tinh_v7.png")
print("Da luu h0_dinh_tinh_v7")
