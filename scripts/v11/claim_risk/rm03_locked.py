import sys, json, warnings, math
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(".").resolve(); sys.path.insert(0, str(ROOT/"scripts/v11")); sys.path.insert(0, str(ROOT/"src")); warnings.simplefilter("ignore")
import nested_tune as N
NB, SEED = 5000, 42
def boot(a, b):
    d = (a - b.reindex(a.index)).to_numpy(); rng = np.random.default_rng(SEED); n = len(d)
    bs = np.array([d[rng.integers(0, n, n)].mean() for _ in range(NB)])
    return dict(n=int(n), mae_a=float(a.mean()), mae_b=float(b.reindex(a.index).mean()), gain=float(d.mean()), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)))
def mac(sys_, e, m): return pd.Series(np.abs(e[m])).groupby(sys_[m]).mean()
out = {}
# ---------------- viscosity
S = N.Setup("visc"); R, D = S.R, S.D
from fuelblend.ml.viscosity_pair import FEATURES
sysarr = R.system_id.to_numpy(); n = len(R); lock = R.role.to_numpy() == "locked"; warm = R.T_K.to_numpy() >= 283.15
dev_sys = set(sysarr[R.role.to_numpy() == "dev"])
Ptr = D.train_set(R, S.P, dev_sys); g, w = D.targets(R, Ptr)
m_cold, m_warm = D.fit_lgb(Ptr, g, w), D.fit_lgb(Ptr, g, w, warm=True)
Pl = S.P[S.P.row.isin(np.where(lock)[0])]
corr_untuned = D.corr_by_row(Pl, m_cold.predict(Pl[FEATURES]), n)
corr_tuned = D.corr_by_row(Pl, m_warm.predict(Pl[FEATURES]), n)   # warm-bin hybrid = warm model where T>=283.15
ref = S.base_err
E = {"refutas": ref, "untuned": ref + corr_untuned, "tuned": ref + corr_tuned}
mk = lock & warm
M = {k: mac(sysarr, e, mk) for k, e in E.items()}
v = dict(n_locked_warm_systems=int(len(M["refutas"])), n_locked_systems=int(len(set(sysarr[lock]))),
         mae={k: float(x.mean()) for k, x in M.items()},
         tuned_vs_refutas=boot(M["refutas"], M["tuned"]), tuned_vs_untuned=boot(M["untuned"], M["tuned"]), untuned_vs_refutas=boot(M["refutas"], M["untuned"]))
worst = pd.Series(np.abs(E["tuned"][mk])).groupby(sysarr[mk]).max()
v["deployed_margin_0.1195_cover"] = [int((worst <= 0.1195).sum()), int(len(worst))]
v["nested_margin_0.1258_cover"] = [int((worst <= 0.1258).sum()), int(len(worst))]
v["locked_systems_by_bin"] = {b: int(R[lock & (R.t_bin.to_numpy() == b)].system_id.nunique()) for b in R.t_bin.unique()}
out["viscosity"] = v
# ---------------- density
S = N.Setup("dens"); R = S.R; sysarr = R.system_id.to_numpy(); lock = R.role.to_numpy() == "locked"; n = len(R)
V5 = dict(objective="regression", n_estimators=400, learning_rate=0.05, num_leaves=15, min_child_samples=40, subsample=0.8, subsample_freq=1,
          colsample_bytree=0.8, reg_lambda=1.0, random_state=42, deterministic=True, force_row_wise=True, n_jobs=4, verbose=-1)
dev_sys = set(sysarr[R.role.to_numpy() == "dev"]); rows = np.where(lock)[0]
E = {"ideal": S.base_err, "untuned": S.err_from(S.fit_predict(V5, 2, dev_sys, rows)), "tuned": S.err_from(S.fit_predict({**S.default, "n_jobs": 4}, 2, dev_sys, rows))}
M = {k: mac(sysarr, e, lock) for k, e in E.items()}
d = dict(n_locked_systems=int(len(M["ideal"])), mae={k: float(x.mean()) for k, x in M.items()},
         tuned_vs_ideal=boot(M["ideal"], M["tuned"]), tuned_vs_untuned=boot(M["untuned"], M["tuned"]), untuned_vs_ideal=boot(M["ideal"], M["untuned"]))
out["density"] = d
print(json.dumps(out, indent=1))
Path("results/v11/claim_risk/rm03_locked_bootstrap.json").write_text(json.dumps(out, indent=1))
