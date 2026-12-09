import numpy as np, pandas as pd
from scipy.optimize import curve_fit
d=pd.read_csv("data/v79_spheroid_data.csv"); t=d.t.values-d.t.values[0]; p=d.V.values/d.V.values.max(); P0=p[0]
f={"Logistic":(lambda t,k,C: C/(1+(C/P0-1)*np.exp(-k*t)),[0.3,1]),
   "Gompertz":(lambda t,k,C: C*np.exp(np.log(P0/C)*np.exp(-k*t)),[0.1,1]),
   "Montroll":(lambda t,k,C,th: C*(1+((C/P0)**th-1)*np.exp(-th*k*t))**(-1/th),[0.5,1,0.5])}
late=t>=30
for m,(g,x0) in f.items():
    b,_=curve_fit(g,t,p,p0=x0,maxfev=20000); r=p-g(t,*b)
    print(m,np.round(b,4),"MSE %.2e late %.2e n_late %d"%(np.mean(r**2),np.mean(r[late]**2),late.sum()))
gp=lambda t,p0,k: np.exp(np.log(p0)*np.exp(-k*t))
b,_=curve_fit(gp,t,p,p0=[0.002,0.1]); r=p-gp(t,*b)
print("Gompertz kieu Pal (C=1)",np.round(b,4),"MSE %.2e late %.2e"%(np.mean(r**2),np.mean(r[late]**2)))

print("--- nguong t_goc>=30 (t'>=26.54)")
late2=d.t.values>=30
for m,(g,x0) in f.items():
    b,_=curve_fit(g,t,p,p0=x0,maxfev=20000); r=p-g(t,*b); print(m,"late %.2e n %d"%(np.mean(r[late2]**2),late2.sum()))
b,_=curve_fit(gp,t,p,p0=[0.002,0.1]); r=p-gp(t,*b); print("Gompertz-Pal late %.2e"%np.mean(r[late2]**2))
