import os
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

OUT = "bao_cao/figures/slide"
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold", "mathtext.fallback": "stixsans",
    "font.size": 17, "axes.labelsize": 17, "legend.fontsize": 15, "xtick.labelsize": 15,
    "ytick.labelsize": 15, "axes.linewidth": 1.0, "lines.linewidth": 2.2,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "xtick.major.width": 1.0, "ytick.major.width": 1.0, "legend.frameon": False,
    "axes.formatter.use_locale": False, "pdf.fonttype": 42,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
})
XANH, CAM, DEN = "#0000FF", "#FF0000", "#000000"
KIEU = {"Logistic": dict(color=CAM, ls="--"), "Gompertz": dict(color=XANH, ls="-"),
        "Montroll": dict(color=DEN, ls="-.")}
DIEM = dict(ls="none", marker="o", ms=5, mfc="white", mec="k", mew=1.0)
XT = "Thời gian t (ngày)"
YV = "Thể tích chuẩn hóa V"
W, H = 6.0, 3.4
phay = mticker.FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",").replace("-", "−"))

d = pd.read_csv("data/v79_spheroid_data.csv")
t = d.t.values - d.t.values[0]
V = d.V.values / d.V.values.max()
V0 = float(V[0])
tg = np.linspace(0, t.max(), 400)
log = lambda tt, k, C: C / (1 + (C / V0 - 1) * np.exp(-k * tt))
gom = lambda tt, k, C: C * np.exp(np.log(V0 / C) * np.exp(-k * tt))
mon = lambda tt, k, C, th: C * (1 + ((C / V0) ** th - 1) * np.exp(-th * k * tt)) ** (-1 / th)
mon_kap = lambda tt, kap, C, th: mon(tt, kap / th, C, th)
F = {"Logistic": (log, [0.3, 1]), "Gompertz": (gom, [0.1, 1]), "Montroll": (mon, [0.5, 1, 0.5])}
P = {m: curve_fit(f, t, V, p0=p0, maxfev=20000)[0] for m, (f, p0) in F.items()}

def luu(fig, ax, ten, x=True, y=True):
    if x:
        ax.xaxis.set_major_formatter(phay)
    if y:
        ax.yaxis.set_major_formatter(phay)
    fig.savefig(f"{OUT}/{ten}.pdf")
    plt.close(fig)

fig, ax = plt.subplots(figsize=(W, H))
ax.plot(t, d.V.values, **DIEM)
ax.set(xlabel=XT, ylabel="Thể tích đo được (mm³)")
luu(fig, ax, "s_du_lieu")

fig, ax = plt.subplots(figsize=(W, H))
ax.plot(t, V, label="Dữ liệu", **DIEM)
for m, (f, _) in F.items():
    ax.plot(tg, f(tg, *P[m]), label=m, **KIEU[m])
ax.set(xlabel=XT, ylabel=YV)
ax.legend(loc="lower right")
luu(fig, ax, "s_nls")

fig, ax = plt.subplots(figsize=(W, H))
MK = {"Logistic": "^", "Gompertz": "o", "Montroll": "s"}
for m, (f, _) in F.items():
    ax.plot(t, V - f(t, *P[m]), marker=MK[m], ms=5, mfc="white", mew=1.0, mec=KIEU[m]["color"],
            lw=1.0, label=m, **KIEU[m])
ax.axhline(0, color="0.4", lw=0.8)
ax.set(xlabel=XT, ylabel="Phần dư", ylim=(-0.2, 0.3))
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, handlelength=2.4,
          columnspacing=1.0, borderaxespad=0.2)
luu(fig, ax, "s_phan_du")

cc = pd.read_csv("ketqua/results/curves.csv")
fig, ax = plt.subplots(figsize=(W, H))
ax.plot(t, V, label="Dữ liệu", **DIEM)
ax.plot(cc.t, cc["NLS Gompertz"], color=XANH, label="NLS")
ax.plot(cc.t, cc["PINN Gompertz"], color=CAM, ls="--", label="PINN")
ax.set(xlabel=XT, ylabel=YV)
ax.legend(loc="lower right")
luu(fig, ax, "s_pinn_gompertz")

L = pd.read_csv("ketqua/results/loss_gompertz.csv")
fig, ax = plt.subplots(figsize=(W, H))
ax.semilogy(L.step, L.loss_data, color=XANH, marker="o", ms=6, mfc="white", mew=1.2, label="$L_{data}$")
ax.semilogy(L.step, L.loss_phys, color=CAM, ls="--", marker="s", ms=6, mfc="white", mew=1.2,
            label="$L_{phys}$")
ax.set(xlabel="Adam iteration", ylabel="Loss value (log scale)")
ax.set_xticks([0, 10000, 20000, 30000])
ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{int(v):,}".replace(",", ".")))
ax.legend(loc="upper right")
luu(fig, ax, "s_loss", x=False, y=False)

fig, ax = plt.subplots(figsize=(W, H))
ax.plot(t, V, label="Dữ liệu", **DIEM)
for m, f, p0, mau in [("Gompertz", gom, [0.1, 1], XANH), ("Montroll", mon_kap, [0.15, 1, 0.5], DEN)]:
    p, cov = curve_fit(f, t, V, p0=p0, maxfev=20000)
    S = np.random.default_rng(0).multivariate_normal(p, cov, 10000)
    S = S[(S > 0).all(1)]
    lo, hi = np.quantile(np.array([f(tg, *s) for s in S]), [0.025, 0.975], axis=0)
    ax.fill_between(tg, lo, hi, color=mau, alpha=0.25, lw=0)
    ax.plot(tg, f(tg, *p), color=mau, ls=KIEU[m]["ls"], label=f"{m} (dải 95%)")
ax.set(xlabel=XT, ylabel=YV)
ax.legend(loc="lower right")
luu(fig, ax, "s_dai_bat_dinh")

def do_nhay(f, p):
    y = f(tg, *p)
    out = []
    for j in range(len(p)):
        h = 1e-6 * p[j]
        a, b = p.copy(), p.copy()
        a[j] += h
        b[j] -= h
        out.append(p[j] * (f(tg, *a) - f(tg, *b)) / (2 * h) / y)
    return out

for m, ten in [("Gompertz", ["k", "C"]), ("Montroll", ["k", "C", "theta"])]:
    S = do_nhay(F[m][0], P[m])
    fig, ax = plt.subplots(figsize=(W, H))
    nhan = {"k": "$S_k$", "C": "$S_C$", "theta": r"$S_\theta$"}
    kieu = {"k": dict(color=XANH, ls="-"), "C": dict(color=CAM, ls="--"), "theta": dict(color=DEN, ls=":")}
    for j, tp in enumerate(ten):
        ax.plot(tg, S[j], label=nhan[tp], **kieu[tp])
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set(xlabel=XT, ylabel="Độ nhạy tương đối")
    ax.legend(loc="upper right")
    luu(fig, ax, f"s_do_nhay_{m.lower()}")
print("da luu", sorted(os.listdir(OUT)))

p, cov = curve_fit(mon, t, V, p0=[0.5, 1, 0.5], maxfev=20000)
S = np.random.default_rng(0).multivariate_normal(p, cov, 3000)
S = S[(S > 0).all(1)]
fig, ax = plt.subplots(figsize=(4.6, 3.6))
ax.scatter(S[:, 0], S[:, 2], s=4, color=XANH, alpha=0.35, lw=0)
ax.plot([p[0]], [p[2]], marker="x", color=CAM, ms=11, mew=2.5, ls="none")
ax.set(xlabel="k", ylabel="θ")
luu(fig, ax, "s_k_theta")

W3, H3 = 4.4, 3.6

def luu3(fig, ax, ten, x=True, y=True):
    luu(fig, ax, ten, x, y)

fig, ax = plt.subplots(figsize=(W, H))
ax.semilogy(t, d.V.values, **DIEM)
ax.set(xlabel=XT, ylabel="Thể tích đo được (mm³)")
luu(fig, ax, "s_du_lieu_log", y=False)

for m in ["Logistic", "Gompertz", "Montroll"]:
    fig, ax = plt.subplots(figsize=(W3, H3))
    ax.plot(t, V, label="Dữ liệu", **DIEM)
    ax.plot(cc.t, cc[f"NLS {m}"], color=XANH, label="NLS")
    ax.plot(cc.t, cc[f"PINN {m}"], color=CAM, ls="--", label="PINN")
    ax.set(xlabel=XT, ylabel=YV, title=m)
    if m == "Logistic":
        ax.legend(loc="lower right", fontsize=13)
    luu3(fig, ax, f"s_pinn_{m.lower()}")

for m, f, p0 in [("Logistic", log, [0.3, 1]), ("Gompertz", gom, [0.1, 1]), ("Montroll", mon_kap, [0.15, 1, 0.5])]:
    p, cov = curve_fit(f, t, V, p0=p0, maxfev=20000)
    S = np.random.default_rng(0).multivariate_normal(p, cov, 10000)
    S = S[(S > 0).all(1)]
    lo, hi = np.quantile(np.array([f(tg, *s) for s in S]), [0.025, 0.975], axis=0)
    fig, ax = plt.subplots(figsize=(W3, H3))
    ax.fill_between(tg, lo, hi, color=XANH, alpha=0.3, lw=0, label="Dải 95%")
    ax.plot(tg, f(tg, *p), color=XANH, label="Nghiệm NLS")
    ax.plot(t, V, label="Dữ liệu", **dict(DIEM, ms=4))
    ax.set(xlabel=XT, ylabel=YV, title=m)
    if m == "Logistic":
        ax.legend(loc="lower right", fontsize=13)
    luu3(fig, ax, f"s_dai_{m.lower()}")

for m, ten in [("Logistic", ["k", "C"]), ("Gompertz", ["k", "C"]), ("Montroll", ["k", "C", "theta"])]:
    S = do_nhay(F[m][0], P[m])
    fig, ax = plt.subplots(figsize=(W3, H3))
    nhan = {"k": "$S_k$", "C": "$S_C$", "theta": r"$S_\theta$"}
    kieu = {"k": dict(color=XANH, ls="-"), "C": dict(color=CAM, ls="--"), "theta": dict(color=DEN, ls=":")}
    for j, tp in enumerate(ten):
        ax.plot(tg, S[j], label=nhan[tp], **kieu[tp])
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set(xlabel=XT, ylabel="Độ nhạy tương đối", title=m)
    ax.legend(loc="upper right", fontsize=13)
    luu3(fig, ax, f"s_nhay3_{m.lower()}")
print("xong v10")

def elip95(ax, mu, cov2, **kw):

    import numpy as _np
    w, v = _np.linalg.eigh(cov2)
    goc = _np.linspace(0, 2 * _np.pi, 300)
    duong = (v @ _np.diag(_np.sqrt(5.991 * _np.maximum(w, 0))) @ _np.vstack([_np.cos(goc), _np.sin(goc)]))
    ax.plot(mu[0] + duong[0], mu[1] + duong[1], **kw)

for m in ["Logistic", "Gompertz"]:
    f, p0 = F[m]
    p, cov = curve_fit(f, t, V, p0=p0, maxfev=20000)
    S = np.random.default_rng(0).multivariate_normal(p, cov, 4000)
    S = S[(S > 0).all(1)]
    fig, ax = plt.subplots(figsize=(4.4, 3.6))
    ax.scatter(S[:, 0], S[:, 1], s=4, color=XANH, alpha=0.35, lw=0)
    elip95(ax, p[:2], cov[:2, :2], color="k", lw=1.8)
    ax.plot(p[0], p[1], "x", color=CAM, ms=11, mew=2.5)
    ax.set(xlabel="$k$", ylabel="$C$", title=m)
    luu(fig, ax, f"s_pt_kC_{m.lower()}")
print("xong pt")
