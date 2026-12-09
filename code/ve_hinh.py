import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from scipy.optimize import curve_fit

OUT = "bao_cao/figures"
W = 5.9

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],

    "mathtext.fontset": "custom", "mathtext.rm": "Times New Roman",
    "mathtext.it": "Times New Roman:italic", "mathtext.bf": "Times New Roman:bold",
    "mathtext.fallback": "stix", "font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.minor.width": 0.4,
    "ytick.minor.width": 0.4, "lines.linewidth": 1.0, "legend.frameon": False,
    "axes.formatter.use_locale": False, "pdf.fonttype": 42,
    "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})

K = "black"
GREY = "0.55"
STYLE = {"Logistic": dict(color=K, ls="--"), "Gompertz": dict(color=K, ls="-"),
         "Montroll": dict(color=K, ls="-.")}
MODELS = list(STYLE)
DATA = dict(ls="none", marker="o", ms=3.2, mfc="white", mec=K, mew=0.6)
XT = r"Thời gian $t$ (ngày)"
import os

KY_V = os.environ.get("KYHIEU") == "V"
SUF = "_v7" if KY_V else ""
YP = r"Thể tích chuẩn hóa $V$" if KY_V else r"Thể tích chuẩn hóa $p$"
RES = r"Phần dư $V_i - V(t_i)$" if KY_V else r"Phần dư $p-\hat p$"

XANH, DO, LA = "#0000FF", "#FF0000", "#000000"
if KY_V:
    STYLE["Logistic"]["color"], STYLE["Gompertz"]["color"], STYLE["Montroll"]["color"] = DO, XANH, LA

def comma(ax, axis="both"):

    fmt = mticker.FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",").replace("-", "−"))
    if axis in ("x", "both"):
        ax.xaxis.set_major_formatter(fmt)
    if axis in ("y", "both"):
        ax.yaxis.set_major_formatter(fmt)

def panel(ax, s):
    ax.set_title(f"({s})", loc="left", fontsize=9, fontweight="bold", pad=3)

def save(fig, name):
    fig.savefig(f"{OUT}/{name}{SUF}.pdf")
    fig.savefig(f"{OUT}/{name}{SUF}.png")
    plt.close(fig)

d = pd.read_csv("data/v79_spheroid_data.csv")
t = d.t.values - d.t.values[0]
V = d.V.values
p = V / V.max()
P0 = p[0]
tg = np.linspace(0, t.max(), 400)

closed = {
    "Logistic": (lambda t, k, C: C / (1 + (C / P0 - 1) * np.exp(-k * t)), [0.3, 1.0]),
    "Gompertz": (lambda t, k, C: C * np.exp(np.log(P0 / C) * np.exp(-k * t)), [0.1, 1.0]),
    "Montroll": (lambda t, k, C, th: C * (1 + ((C / P0) ** th - 1) * np.exp(-th * k * t)) ** (-1 / th),
                 [0.5, 1.0, 0.5]),
}
mu = {
    "Logistic": lambda q, k, C: k * (1 - q / C),
    "Gompertz": lambda q, k, C: k * np.log(C / q),
    "Montroll": lambda q, k, C, th: k * (1 - (q / C) ** th),
}
fit = {m: curve_fit(closed[m][0], t, p, p0=closed[m][1], maxfev=20000)[0] for m in MODELS}
for m in MODELS:
    print(m, np.round(fit[m], 4))

fig, ax = plt.subplots(1, 2, figsize=(W, 2.4))
for a in ax:
    a.plot(t, V, **DATA)
    a.set_xlabel(XT)
ax[0].set_ylabel(r"Thể tích đo được (mm$^3$)" if KY_V else r"Thể tích $V$")
ax[1].set_yscale("log")
ax[1].set_ylabel(r"Thể tích đo được (mm$^3$)" if KY_V else r"Thể tích $V$ (thang logarit)")
comma(ax[0])
for a, s in zip(ax, "ab"):
    panel(a, s)
fig.tight_layout()
save(fig, "h1_du_lieu")

n0 = 10
b, a0 = np.polyfit(t[:n0], np.log(p[:n0]), 1)
print(f"h2: mu 10 diem dau = {b:.4f}/ngay, nhan doi {np.log(2) / b:.2f} ngay")
mt = pd.read_csv("ketqua/results/mu_thuc_nghiem.csv")
qg = np.linspace(0.004, 0.95, 400)
fig, ax = plt.subplots(1, 2, figsize=(W, 2.5))
ax[0].plot(t, np.log(p), **DATA)
tt = np.linspace(0, t[n0 - 1] + 6, 50)
ax[0].plot(tt, a0 + b * tt, color=K, lw=0.8)
ax[0].set_xlabel(XT)
ax[0].set_ylabel(r"$\ln\,p$")
ax[1].plot(mt.p, mt.mu, label="Thực nghiệm", **DATA)
for m in MODELS:
    C = fit[m][1]
    q = qg[qg < C]
    ax[1].plot(q, mu[m](q, *fit[m]), label=m, **STYLE[m])
ax[1].axhline(0, color=GREY, lw=0.5)
ax[1].set_xlabel(YP)
ax[1].set_ylabel(r"Tốc độ tăng riêng $\mu$ (ngày$^{-1}$)")
ax[1].legend(loc="upper right")
comma(ax[0])
comma(ax[1])
for a, s in zip(ax, "ab"):
    panel(a, s)
fig.tight_layout()
save(fig, "h2_quan_sat")

fig, ax = plt.subplots(1, 2, figsize=(W, 2.5))
pstar = {}
for m in MODELS:
    k, C = fit[m][:2]
    q = np.linspace(0.004, C, 400)
    ax[0].plot(q, mu[m](q, *fit[m]), label=m, **STYLE[m])
    F = q * mu[m](q, *fit[m])
    ax[1].plot(q, F, label=m, **STYLE[m])
    th = fit[m][2] if m == "Montroll" else None
    ps = {"Logistic": C / 2, "Gompertz": C / np.e, "Montroll": C * (1 + (th or 1)) ** (-1 / (th or 1))}[m]
    pstar[m] = ps
    ax[1].plot(ps, ps * mu[m](ps, *fit[m]), "o", ms=3.2, color=K)
print("h3: p* =", {m: round(v, 3) for m, v in pstar.items()})
ax[0].set_xlabel(YP)
ax[0].set_ylabel(r"$\mu(p)$ (ngày$^{-1}$)")
ax[0].set_ylim(0, None)
ax[0].legend(loc="upper right")
ax[1].set_xlabel(YP)
ax[1].set_ylabel(r"$dp/dt$ (ngày$^{-1}$)")
ax[1].set_ylim(0, None)
for a, s in zip(ax, "ab"):
    comma(a)
    panel(a, s)
fig.tight_layout()
save(fig, "h3_gia_thiet")

MK = {"Logistic": "^", "Gompertz": "o", "Montroll": "s"}
fig, ax = plt.subplots(1, 2, figsize=(W, 2.5))
ax[0].plot(t, p, label="Dữ liệu", **DATA)
for m in MODELS:
    ax[0].plot(tg, closed[m][0](tg, *fit[m]), label=m, **STYLE[m])
    r = p - closed[m][0](t, *fit[m])
    ax[1].plot(t, r, label=m, marker=MK[m], ms=2.8, mfc="white", mec=STYLE[m]["color"] if KY_V else K,
               mew=0.5, color=STYLE[m]["color"] if KY_V else GREY, lw=0.5, ls=STYLE[m]["ls"])
ax[1].axhline(0, color=K, lw=0.5)
ax[0].set_xlabel(XT)
ax[0].set_ylabel(YP)
ax[0].legend(loc="lower right")
ax[1].set_xlabel(XT)
ax[1].set_ylabel(RES)
ax[1].set_ylim(-0.19, 0.30 if KY_V else 0.25)
if KY_V:
    ax[1].legend(loc="upper left", ncol=1, handlelength=2.6, fontsize=7)
else:
    ax[1].legend(loc="upper center", ncol=3, handlelength=2.6, columnspacing=1.0)
for a, s in zip(ax, "ab"):
    comma(a)
    panel(a, s)
fig.tight_layout()
save(fig, "h4_nls")

cc = pd.read_csv("ketqua/results/curves.csv")
fig, ax = plt.subplots(1, 3, figsize=(W, 2.3), sharey=True)
for a, m in zip(ax, MODELS):
    a.plot(t, p, label="Dữ liệu", **DATA)
    if KY_V:
        a.plot(cc.t, cc[f"NLS {m}"], color=XANH, lw=1.1, ls="-", label="NLS")
        a.plot(cc.t, cc[f"PINN {m}"], color=DO, lw=0.9, ls="--", label="PINN")
    else:
        a.plot(cc.t, cc[f"NLS {m}"], color=GREY, lw=1.3, label="NLS")
        a.plot(cc.t, cc[f"PINN {m}"], color=K, lw=0.8, label="PINN")
    a.set_xlabel(XT)
    a.set_title(m, fontsize=9, pad=3)
    comma(a)
ax[0].set_ylabel(YP)
ax[0].legend(loc="upper left", handlelength=1.8)
for a, s in zip(ax, "abc"):
    panel(a, s)
fig.tight_layout()
save(fig, "h5_pinn_nls")

L = pd.read_csv("ketqua/results/loss_gompertz.csv")
fig, ax = plt.subplots(figsize=(W * 0.55, 2.3))
ax.semilogy(L.step, L.loss_data, color=XANH if KY_V else K, ls="-", marker="o", ms=3, mfc="white", mew=0.6,
            label=r"$L_{\mathrm{data}}$" if KY_V else r"$\mathcal{L}_{\mathrm{data}}$")
ax.semilogy(L.step, L.loss_phys, color=DO if KY_V else K, ls="--", marker="s", ms=3, mfc="white", mew=0.6,
            label=r"$L_{\mathrm{phys}}$" if KY_V else r"$\mathcal{L}_{\mathrm{phys}}$")
ax.set_xlabel("Adam iteration" if KY_V else "Vòng lặp Adam")
ax.set_ylabel("Giá trị hàm mất mát (thang logarit)")
ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{int(v):,}".replace(",", ".")))
ax.legend(loc="upper right")
fig.tight_layout()
save(fig, "h6_loss_pinn")
print("Da luu h1-h6 (.pdf, .png) vao", OUT)
