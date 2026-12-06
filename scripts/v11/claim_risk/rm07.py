import sys, json, warnings
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(".").resolve(); sys.path.insert(0, str(ROOT/"scripts/v11")); sys.path.insert(0, str(ROOT/"src")); warnings.simplefilter("ignore")
import nested_tune as N
from fuelblend.ml.viscosity_pair import FEATURES
S = N.Setup("visc"); R, D = S.R, S.D; n = len(R); sysarr = R.system_id.to_numpy()
Ptr = D.train_set(R, S.P, set(sysarr[R.role.to_numpy()=="dev"])); g, w = D.targets(R, Ptr)
mc, mw = D.fit_lgb(Ptr, g, w), D.fit_lgb(Ptr, g, w, warm=True)
T = R.T_K.to_numpy(); sel = np.where((T >= 283.15) & (T <= 293.15))[0]
Ps = S.P[S.P.row.isin(sel)]
dc = D.corr_by_row(Ps, mc.predict(Ps[FEATURES]), n)[sel]; dw = D.corr_by_row(Ps, mw.predict(Ps[FEATURES]), n)[sel]
delta = dw - dc; ad = np.abs(delta)
pct = (np.exp(ad) - 1) * 100
out = dict(n_rows=int(len(sel)), n_systems=int(len(set(sysarr[sel]))), mean_abs_step_ln=float(ad.mean()), median=float(np.median(ad)),
           p95=float(np.percentile(ad, 95)), p99=float(np.percentile(ad, 99)), max=float(ad.max()),
           mean_abs_step_pct=float(pct.mean()), p95_pct=float(np.percentile(pct, 95)), max_pct=float(pct.max()),
           mean_abs_corr_cold=float(np.abs(dc).mean()), mean_abs_corr_warm=float(np.abs(dw).mean()))
print(json.dumps(out, indent=1)); Path("results/v11/claim_risk/rm07_step.json").write_text(json.dumps(out, indent=1))
print("R columns:", list(R.columns))
