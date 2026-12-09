import sys
import pandas as pd

sys.argv = [sys.argv[0]]
src = open("code/pinn_v79.py", encoding="utf-8").read()
exec(src[:src.index("\nclosed = {")])

goc = pd.read_csv("ketqua/results/results.csv").set_index("method")
rows = []
for name in ["Gompertz", "Logistic", "Montroll"]:
    f, par, lh = train_pinn(name)
    lphys, ldata = [float(x) for x in lh.loss_train[-1]]
    r = goc.loc[f"PINN {name}"]
    rows.append(dict(mo_hinh=name, L_data=ldata, L_phys=lphys, k=par["k"], C=par["C"],
                     theta=par.get("theta"), k_goc=r.k, C_goc_chuan_hoa=r.C, MSE_goc=r.MSE_full))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv("ketqua/results/pinn_loss_cuoi.csv", index=False)
