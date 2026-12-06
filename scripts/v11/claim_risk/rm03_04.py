import json, math
import numpy as np, pandas as pd
from scipy.stats import spearmanr
rs = pd.read_csv("results/v5/BASE/delta_ml_viscosity/rows_scored.csv")
dd = pd.read_csv("data/unified/measurements_dedup.csv", usecols=["property","system_id","kind","T_K"])
ids = set(dd.system_id.unique())
lock = rs[rs.role=="locked"]; ls = lock.system_id.unique()
miss = [s for s in ls if s not in ids]
print("locked systems", len(ls), "not in dedup by id:", len(miss), miss)
print(lock[lock.system_id.isin(miss)].groupby("system_id").agg(rows=("T_K","size"), n_comp=("n_comp","first"), src=("source","first"), tmin=("T_K","min"), tmax=("T_K","max")))
vd = dd[dd.property.str.contains("visc", case=False)]
print("viscosity props:", dd.property[dd.property.str.contains("visc",case=False)].unique()[:5], "| locked in visc dedup:", len(set(ls)&set(vd.system_id)))
print("locked sources:", lock.groupby("system_id").source.first().value_counts().to_dict())
# RM-04 row-count confounding on dev OOF
def conf(s, a=0.10):
    s = np.sort(np.asarray(s)); n = len(s); k = math.ceil((n+1)*(1-a)); return float(s[k-1]) if k <= n else float("inf")
dev = rs[rs.role=="dev"].copy(); dev["ae"] = dev.resid_ml.abs()
res = {}
rng = np.random.default_rng(42)
for b, g in dev.groupby("t_bin"):
    sc = g.groupby("system_id").agg(worst=("ae","max"), rows=("ae","size"), mean=("ae","mean"))
    rho, p = spearmanr(sc.rows, sc.worst)
    r = dict(n_sys=int(len(sc)), rows_mean=float(sc.rows.mean()), rows_max=int(sc.rows.max()), spearman_rows_worst=float(rho), p=float(p),
             margin_worst=conf(sc.worst))
    if len(sc) >= 9:
        r["margin_mean_residual_score"] = conf(sc["mean"])
        for cap in (3, 5, 10):
            ms = []
            for _ in range(200):
                w = g.groupby("system_id").ae.apply(lambda x: x.sample(min(len(x), cap), random_state=int(rng.integers(1e9))).max())
                ms.append(conf(w))
            r[f"margin_cap{cap}_median"] = float(np.median(ms)); r[f"margin_cap{cap}_p5_p95"] = [float(np.percentile(ms,5)), float(np.percentile(ms,95))]
        r["margin_rows_le10_sys"] = conf(sc[sc.rows<=10].worst) if (sc.rows<=10).sum()>=9 else None
        r["margin_rows_gt10_sys"] = conf(sc[sc.rows>10].worst) if (sc.rows>10).sum()>=9 else None
        r["n_le10"], r["n_gt10"] = int((sc.rows<=10).sum()), int((sc.rows>10).sum())
    res[b] = r
print(json.dumps(res, indent=1))
json.dump(res, open("results/v11/claim_risk/rm04_rowcount.json","w"), indent=1)
