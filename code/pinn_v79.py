import os
import sys
os.environ["DDE_BACKEND"] = "pytorch"

import numpy as np
import pandas as pd
import torch
import deepxde as dde
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

dde.config.set_random_seed(0)
W_PHYS = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
LOG_RES = len(sys.argv) > 2 and sys.argv[2] == "log"
OUT = ("ketqua/results_log" if LOG_RES else "ketqua/results") + ("" if W_PHYS == 1 else f"_w{W_PHYS:g}")
os.makedirs(OUT, exist_ok=True)

d = pd.read_csv("data/v79_spheroid_data.csv")
t = d.t.values - d.t.values[0]
VMAX = d.V.max()
p = d.V.values / VMAX
P0, T = float(p[0]), float(t.max())
LATE = t >= 30
tg = np.linspace(0, T, 400)

def train_pinn(name, iters=30000):
    logk = dde.Variable(float(np.log(0.1)))
    logC = dde.Variable(0.0)
    logth = dde.Variable(float(np.log(0.5)))
    vars_ = [logk, logC] + ([logth] if name == "Montroll" else [])

    def ode(x, y):
        k, C, th = torch.exp(logk), torch.exp(logC), torch.exp(logth)
        dy = dde.grad.jacobian(y, x, i=0)
        if name == "Gompertz":
            f = -k * y * torch.log(y / C)
        elif name == "Logistic":
            f = k * y * (1 - y / C)
        else:
            f = k * y * (1 - (y / C) ** th)
        return (dy - f) / y if LOG_RES else dy - f

    geom = dde.geometry.TimeDomain(0, T)
    observe = dde.icbc.PointSetBC(t[:, None], p[:, None], component=0)
    data = dde.data.PDE(geom, ode, [observe], num_domain=50, anchors=t[:, None])

    net = dde.nn.FNN([1] + [50] * 3 + [1], "tanh", "Glorot normal")
    net.apply_feature_transform(lambda x: x / T)
    net.apply_output_transform(lambda x, y: P0 * torch.exp(x / T * y))

    model = dde.Model(data, net)
    model.compile("adam", lr=1e-3, loss_weights=[W_PHYS, 1], external_trainable_variables=vars_)
    losshistory, _ = model.train(iterations=iters, display_every=5000)
    if LOG_RES:
        dde.optimizers.config.set_LBFGS_options(maxiter=5000)
        model.compile("L-BFGS", loss_weights=[W_PHYS, 1], external_trainable_variables=vars_)
        losshistory, _ = model.train(display_every=1000)

    par = {"k": float(torch.exp(logk)), "C": float(torch.exp(logC))}
    if name == "Montroll":
        par["theta"] = float(torch.exp(logth))
    f = lambda tq: model.predict(np.asarray(tq, dtype=float)[:, None]).ravel()
    return f, par, losshistory

closed = {
    "Gompertz": (lambda t, k, C: C * np.exp(np.log(P0 / C) * np.exp(-k * t)), [0.1, 1.0]),
    "Logistic": (lambda t, k, C: C / (1 + (C / P0 - 1) * np.exp(-k * t)), [0.3, 1.0]),
    "Montroll": (lambda t, k, C, th: C * (1 + ((C / P0) ** th - 1) * np.exp(-th * k * t)) ** (-1 / th),
                 [0.5, 1.0, 0.5]),
}

def metrics(yhat):
    r = p - yhat
    mse = np.mean(r ** 2)
    return {"MSE_full": mse, "MSE_late": np.mean(r[LATE] ** 2), "RMSE": np.sqrt(mse),
            "MAE": np.mean(np.abs(r)), "R2": 1 - np.sum(r ** 2) / np.sum((p - p.mean()) ** 2)}

def aicc(yhat, K):
    n, K = len(p), K + 1
    return n * np.log(np.sum((p - yhat) ** 2) / n) + 2 * K + 2 * K * (K + 1) / (n - K - 1)

rows, curves, hists = [], {}, {}
for name in ["Gompertz", "Logistic", "Montroll"]:
    print(f"\n===== PINN {name} =====", flush=True)
    f, par, lh = train_pinn(name)
    curves[f"PINN {name}"] = f(tg)
    hists[name] = lh
    g, q0 = closed[name]
    ode_sol = g(tg, *par.values())
    rows.append({"method": f"PINN {name}", **par, "C_goc": par["C"] * VMAX, **metrics(f(t)),
                 "lech_ODE": np.sqrt(np.mean((curves[f"PINN {name}"] - ode_sol) ** 2))})

    q, _ = curve_fit(g, t, p, p0=q0, maxfev=20000)
    par = dict(zip(["k", "C", "theta"], q))
    curves[f"NLS {name}"] = g(tg, *q)
    rows.append({"method": f"NLS {name}", **par, "C_goc": par["C"] * VMAX,
                 **metrics(g(t, *q)), "AICc": aicc(g(t, *q), len(q))})

print("\n===== NN thuan du lieu =====", flush=True)
torch.manual_seed(0)
nn = torch.nn.Sequential(torch.nn.Linear(1, 50), torch.nn.Tanh(), torch.nn.Linear(50, 50), torch.nn.Tanh(),
                         torch.nn.Linear(50, 50), torch.nn.Tanh(), torch.nn.Linear(50, 1), torch.nn.Sigmoid())
tt = torch.tensor(t[:, None] / T, dtype=torch.float32)
pt = torch.tensor(p[:, None], dtype=torch.float32)
opt = torch.optim.Adam(nn.parameters(), lr=1e-3)
for _ in range(5000):
    opt.zero_grad()
    loss = torch.mean((nn(tt) - pt) ** 2)
    loss.backward()
    opt.step()
with torch.no_grad():
    curves["NN thuan du lieu"] = nn(torch.tensor(tg[:, None] / T, dtype=torch.float32)).numpy().ravel()
    rows.append({"method": "NN thuan du lieu", **metrics(nn(tt).numpy().ravel())})

res = pd.DataFrame(rows)
res.to_csv(f"{OUT}/results.csv", index=False)
pd.set_option("display.width", 220)
print("\n", res.round(4).to_string(index=False))

pd.DataFrame({"t": tg, **curves}).to_csv(f"{OUT}/curves.csv", index=False)
_lh = hists["Gompertz"]
pd.DataFrame(np.c_[_lh.steps, np.array(_lh.loss_train)], columns=["step", "loss_phys", "loss_data"]).to_csv(
    f"{OUT}/loss_gompertz.csv", index=False)

plt.figure(figsize=(6, 4))
plt.plot(t, p, "ro", ms=4, label="data (chuan hoa)")
plt.plot(tg, curves["PINN Gompertz"], "b-", label="PINN Gompertz")
plt.xlabel("t (ngay)"); plt.ylabel("V / max V"); plt.legend(); plt.grid(alpha=.3)
plt.tight_layout(); plt.savefig(f"{OUT}/fig_pinn_gompertz.png", dpi=150)

plt.figure(figsize=(6, 4))
lh = hists["Gompertz"]
L = np.array(lh.loss_train)
plt.semilogy(lh.steps, L[:, 0], label="physics loss")
plt.semilogy(lh.steps, L[:, 1], label="data loss")
plt.xlabel("vong lap"); plt.legend(); plt.grid(alpha=.3)
plt.tight_layout(); plt.savefig(f"{OUT}/fig_loss_gompertz.png", dpi=150)

fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
for a, log in zip(ax, [False, True]):
    a.plot(t, p, "ko", ms=4, label="data")
    for key, st in [("PINN Gompertz", "r-"), ("PINN Logistic", "g-"), ("PINN Montroll", "b-"),
                    ("NN thuan du lieu", "m--")]:
        a.plot(tg, curves[key], st, label=key)
    a.set_xlabel("t (ngay)"); a.grid(alpha=.3)
    a.set_title("thang log" if log else "thang tuyen tinh")
    if log:
        a.set_yscale("log")
    else:
        a.legend()
plt.tight_layout(); plt.savefig(f"{OUT}/fig_compare.png", dpi=150)
print("Da luu ket qua vao", OUT)
