import sys, json, warnings
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(".").resolve(); sys.path.insert(0, str(ROOT/"scripts/v11")); sys.path.insert(0, str(ROOT/"src")); warnings.simplefilter("ignore")
import nested_tune as N
from sklearn.model_selection import GroupKFold
S = N.Setup("dens"); R = S.R; n = len(R)
V5 = dict(objective="regression", n_estimators=400, learning_rate=0.05, num_leaves=15, min_child_samples=40, subsample=0.8, subsample_freq=1,
          colsample_bytree=0.8, reg_lambda=1.0, random_state=42, deterministic=True, force_row_wise=True, n_jobs=4, verbose=-1)
TUN = {**S.default, "n_jobs": 4}
c5, ct = np.zeros(n), np.zeros(n)
for a, b in GroupKFold(n_splits=5).split(S.dev_rows, groups=S.sysarr[S.dev_rows]):
    tr, te = S.dev_rows[a], S.dev_rows[b]; trs = set(S.sysarr[tr])
    c5[te] = S.fit_predict(V5, 2, trs, te)[te]; ct[te] = S.fit_predict(TUN, 2, trs, te)[te]
errs = {"ideal": S.base_err, "v5": S.err_from(c5), "tuned": S.err_from(ct)}
dev = R.role.to_numpy() == "dev"
nc = R.groupby("system_id").n_comp.max()
rows = R[dev].groupby("system_id").size()
out = {}
for name, e in errs.items():
    mac = pd.Series(np.abs(e[dev]), index=R.system_id[dev]).groupby(level=0).mean()
    tern = nc[nc >= 3].index.intersection(mac.index)
    big = rows[tern].idxmax()
    rl = lambda ids: float(np.abs(e[dev & R.system_id.isin(ids).to_numpy()]).mean())
    out[name] = dict(n_tern_sys=len(tern), macro_tern=float(mac[tern].mean()), row_tern=rl(tern), big_sys_rows=int(rows[big]),
                     macro_tern_ex_big=float(mac[tern.drop(big)].mean()), row_tern_ex_big=rl(tern.drop(big)),
                     macro_all_dev=float(mac.mean()), macro_binary=float(mac[nc[nc < 3].index.intersection(mac.index)].mean()))
print(json.dumps(out, indent=1))
Path("results/v11/claim_risk/rm05_ternary.json").write_text(json.dumps(out, indent=1))
