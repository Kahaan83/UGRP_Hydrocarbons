import sys, json, warnings
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(".").resolve(); sys.path.insert(0, str(ROOT/"scripts/v11")); sys.path.insert(0, str(ROOT/"src")); warnings.simplefilter("ignore")
import nested_tune as N
from fuelblend.ml.viscosity_pair import FEATURES, context
from sklearn.model_selection import GroupKFold
S = N.Setup("visc"); R, D, P = S.R, S.D, S.P; n = len(R); ctx = context()
T = R.T_K.to_numpy(); sysarr = R.system_id.to_numpy(); role = R.role.to_numpy()
ln_ref = R.ln_pred.to_numpy(); ln_meas = R.ln_meas.to_numpy()
ln_arr, ln_km = np.zeros(n), np.zeros(n)
for k, (ii, x) in enumerate(zip(R.ii, R.x)):
    le, _ = ctx.prov.lookup(np.array(ii)[None, :], T[k]); le = le[0]; x = np.array(x, float)
    ln_arr[k] = (x * le).sum()
    ln_km[k] = 3.0 * np.log((x * np.exp(le / 3.0)).sum())
bases = {"refutas": ln_ref, "arrhenius": ln_arr, "kendall_monroe": ln_km}
NB = 5000
def mac(e, m): return pd.Series(np.abs(e[m])).groupby(sysarr[m]).mean()
def boot(a, b):
    d = (a - b.reindex(a.index)).to_numpy(); rng = np.random.default_rng(42); k = len(d)
    bs = np.array([d[rng.integers(0, k, k)].mean() for _ in range(NB)])
    return dict(n=int(k), mae_a=float(a.mean()), mae_b=float(b.reindex(a.index).mean()), gain=float(d.mean()), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)))
dev, lock = role == "dev", role == "locked"; warm = T >= 283.15
sets = {"dev_warm": dev & warm, "locked_warm": lock & warm, "dev_cold": dev & ~warm, "dev_all": dev}
dev_rows = np.where(dev)[0]
out = {}
for name, lp in bases.items():
    R2 = R.copy(); R2["ln_pred"] = lp
    err0 = lp - ln_meas
    # pair correction (v5 untuned settings, all temperatures) fit on this base's residuals
    oof = np.zeros(n)
    for tr, te in GroupKFold(n_splits=5).split(dev_rows, groups=sysarr[dev_rows]):
        Ptr = D.train_set(R2, P, set(sysarr[dev_rows[tr]])); g, w = D.targets(R2, Ptr); m = D.fit_lgb(Ptr, g, w)
        rows = dev_rows[te]; Pte = P[P.row.isin(rows)]
        oof[rows] = D.corr_by_row(Pte, m.predict(Pte[FEATURES]), n)[rows]
    Ptr = D.train_set(R2, P, set(sysarr[dev])); g, w = D.targets(R2, Ptr); m = D.fit_lgb(Ptr, g, w)
    Pl = P[P.row.isin(np.where(lock)[0])]; lc = D.corr_by_row(Pl, m.predict(Pl[FEATURES]), n)
    err1 = err0 + np.where(lock, lc, oof)
    r = {}
    for sn, mk in sets.items():
        a, b = mac(err0, mk), mac(err1, mk)
        r[sn] = dict(base_mae=float(a.mean()), corrected_mae=float(b.mean()), gain_vs_own_base=boot(a, b))
    out[name] = r
    print(name, {s: (round(v["base_mae"], 4), round(v["corrected_mae"], 4)) for s, v in r.items()}, flush=True)
# paired comparison of corrected models and of bases vs Refutas on locked warm
E = {}
for name, lp in bases.items():
    E[name] = lp - ln_meas
cmp = {}
for nm in ("arrhenius", "kendall_monroe"):
    for s in ("dev_warm", "locked_warm"):
        cmp[f"{nm}_vs_refutas_base_{s}"] = boot(mac(E[nm], sets[s]), mac(E["refutas"], sets[s]))
out["base_comparison_(a=rule, b=refutas; gain>0 means Refutas better)"] = cmp
Path("results/v11/claim_risk/rm12_mixing_rules.json").write_text(json.dumps(out, indent=1))
print(json.dumps(cmp, indent=1)[:1800])
