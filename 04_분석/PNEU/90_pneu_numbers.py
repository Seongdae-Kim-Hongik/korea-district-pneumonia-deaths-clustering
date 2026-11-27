#!/usr/bin/env python3
# 90_pneu_numbers.py - Collects the reported numbers (including the Kendall trend test of yearly Moran's I) from the result tables into numbers_pneu.json with credibility flags and input hashes.
# Part of the code for: Analysis code for a district-level Bayesian spatiotemporal study of pneumonia deaths in Korea, 2011-2024. License: MIT.
import os, json, hashlib, glob
import numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, "results_main"); PAN = os.path.join(os.path.dirname(os.path.dirname(H)), "02_패널")
rd = lambda f, d=R: pd.read_csv(os.path.join(d, f)) if os.path.exists(os.path.join(d, f)) else None
N = {}
def irrrow(r): return dict(IRR=float(r.IRR), lo=float(r.lo), hi=float(r.hi), P_gt1=float(getattr(r, "P_gt1", float("nan"))), cred=bool(r.cred))
key = lambda c: c.replace("ext__", "").replace("_sr", "").replace("walking_practice_rate", "walking_rate")
P = pd.read_csv(os.path.join(H, "panel_PNEU_main.csv"))
nat = P.groupby("year").agg(cases=("cases", "sum"), off=("offset", "sum")); nat["rate"] = nat.cases / nat.off * 1e5
N["panel"] = dict(n_rows=int(len(P)), n_regions=int(P.key.nunique()), y0=int(P.year.min()), y1=int(P.year.max()), total_cases=float(P.cases.sum()),
                  cases_y0=float(nat.cases.iloc[0]), cases_y1=float(nat.cases.iloc[-1]), rate_y0=float(nat.rate.iloc[0]), rate_y1=float(nat.rate.iloc[-1]),
                  rate_ratio=float(nat.rate.iloc[-1] / nat.rate.iloc[0]), women_y1=float(nat.off.iloc[-1]))
N["national_rate"] = {str(y): float(v) for y, v in nat.rate.items()}
pool = P.assign(SIR=P.cases / P.E).groupby("key").agg(c=("cases", "sum"), e=("E", "sum")); pool["sir"] = pool.c / pool.e
N["panel"].update(sir_min=float(pool.sir.min()), sir_max=float(pool.sir.max()), sir_p10=float(pool.sir.quantile(.1)), sir_p90=float(pool.sir.quantile(.9)))
desc = {}
for c in [c for c in P.columns if c.endswith("_raw")]:
    g = P.groupby("year")[c].mean(); desc[key(c[:-4])] = dict(mean=float(P[c].mean()), sd=float(P[c].std()), y0=float(g.iloc[0]), y1=float(g.iloc[-1]))
N["desc"] = desc
m = rd("S3_main_IRR.csv"); N["main"] = {key(r.cov): irrrow(r) | dict(role=r.role) for r in m.itertuples()}
f = rd("S3_main_fit.csv").iloc[0]; N["fit"] = dict(WAIC=float(f.WAIC), DIC=float(f.DIC), phi=float(f.phi), RR_min=float(f.RR_min), RR_max=float(f.RR_max), n_hot=int(f.n_hotspot), n_cold=int(f.n_coldspot), n_cred_hyp=int(f.n_cred_hyp))
h = rd("S3_main_hyper.csv"); ph = h[h.hyperpar.str.startswith("Phi")].iloc[0]; N["fit"].update(phi_lo=float(ph["X0.025quant"]), phi_hi=float(ph["X0.975quant"]))
lk = rd("S1c_likelihood5.csv"); N["lik"] = {r.family: float(r.WAIC) for r in lk.itertuples()}
mo = rd("S8_residual_moran.csv"); N["moran"] = {r.quantity: dict(I=float(r.moran_I), p=float(r.p_perm)) for r in mo.itertuples()}
my = rd("S6_moran_year.csv"); N["moran_year"] = dict(min=float(my.moran_I.min()), max=float(my.moran_I.max()), y0=float(my.moran_I.iloc[0]), y1=float(my.moran_I.iloc[-1]))
from scipy.stats import kendalltau
_kt = kendalltau(my.year, my.moran_I); N["moran_year"].update(tau=float(_kt.correlation), p_tau=float(_kt.pvalue), mean_early=float(my[my.year <= 2017].moran_I.mean()), mean_late=float(my[my.year >= 2018].moran_I.mean()),
    n_early=int((my.year <= 2017).sum()), n_late=int((my.year >= 2018).sum()))
eb = rd("S11b_moran_yearly_EB.csv"); _ke = kendalltau(eb.year, eb.moran_I)
N["moran_eb"] = dict(tau=float(_ke.correlation), p_tau=float(_ke.pvalue), mean_early=float(eb[eb.year <= 2017].moran_I.mean()), mean_late=float(eb[eb.year >= 2018].moran_I.mean()))
rt = rd("S1b_refit_twice.csv"); N["refit"] = dict(dWAIC=float(rt.dWAIC.iloc[0]), dcoef=float(rt.max_abs_dlogcoef.iloc[0]))
nc = rd("S3_negcontrol.csv"); N["negctl"] = {key(r.cov): irrrow(r) for r in nc.itertuples()}
it = rd("S4_interaction.csv"); N["interact"] = {f"{key(r.cov)}|{r.window}": dict(ratio=float(r.IRR_ratio), lo=float(r.lo), hi=float(r.hi), cred=bool(r.cred)) for r in it.itertuples()}
wg = rd("S4c_window_grid_table.csv"); N["window"] = {f"{key(r.cov)}|{r.window}": irrrow(r) for r in wg.itertuples()}
cv = rd("S5_covid.csv"); N["covid"] = {f"{key(r.cov)}|{r.term}": irrrow(r) for r in cv.itertuples()}
mv = rd("S7_multiverse_summary.csv")
if mv is not None: N["multiverse"] = {key(r.cov): {k: (float(v) if isinstance(v, (int, float, np.floating, np.integer)) and not isinstance(v, bool) else (bool(v) if isinstance(v, (bool, np.bool_)) else str(v))) for k, v in r._asdict().items() if k not in ("Index", "cov")} for r in mv.itertuples()}
st = {}
for f in sorted(glob.glob(os.path.join(R, "S43_part_*.csv"))):
    d = pd.read_csv(f); an = os.path.basename(f)[9:-4]
    st[an] = {key(r.cov): irrrow(r) | dict(WAIC=float(r.WAIC)) for r in d.itertuples() if r.role in ("hypothesis", "forced")}
N["struct"] = st
t1 = rd("S9_typeI_IRR.csv")
if t1 is not None: N["typeI"] = dict(WAIC=float(t1.WAIC.iloc[0]), **{key(r.cov): irrrow(r) for r in t1.itertuples() if r.role == "hypothesis"})
s6 = rd("S6_spatial_RR.csv")
if s6 is not None:
    s6["sigungu_cd"] = s6.sigungu_cd.astype(str); cap = s6.sigungu_cd.str[:2].isin(["11", "23", "31"])
    gun = s6.fbd_region.str.endswith("군")
    N["geo"] = dict(hot_capital=int(((s6["class"] == "hotspot") & cap).sum()), cold_capital=int(((s6["class"] == "coldspot") & cap).sum()), hot_gun=int(((s6["class"] == "hotspot") & gun).sum()), cold_gun=int(((s6["class"] == "coldspot") & gun).sum()), n_capital=int(cap.sum()), hot_metro=int(((s6["class"] == "hotspot") & s6.sigungu_cd.str[:2].isin(["11", "21", "22", "23", "24", "25", "26"])).sum()), n_gun=int(gun.sum()), n_hot=int((s6["class"] == "hotspot").sum()), n_cold=int((s6["class"] == "coldspot").sum()))
sens = {}
for v in ["s577", "s2", "sc", "x2021", "y1524", "x2011"]:
    s = rd("S3_main_IRR.csv", os.path.join(H, f"results_{v}"))
    if s is not None: sens[v] = {key(r.cov): irrrow(r) for r in s.itertuples() if r.role == "hypothesis"}
N["sens"] = sens
for nm, fn in [("sens_suite", "S50_sens_combined.csv"), ("ppc", "S42_ppc.csv")]:
    d = rd(fn)
    if d is not None: N[nm + "_rows"] = int(len(d))
K3 = ["ext__influenza_vaccination_rate", "current_smoking_rate", "ltc_hospitals_per_100k_65", "general_hospitals_per_100k"]; r2 = {}
KX = K3 + ["ext__chewing_discomfort_65plus", "basic_livelihood_rate", "ext__annual_mean_temperature", "walking_practice_rate", "physicians_per_1000", "pop80_share"]
def _pick(d, an, covcol="cov"):
    if d is None: return
    for k in KX:
        x = d[d[covcol] == k]
        if len(x): x = x.iloc[0]; r2.setdefault(an, {})[k.replace("ext__", "").replace("walking_practice_rate", "walking_rate")] = dict(IRR=float(x.IRR), lo=float(x.lo), hi=float(x.hi), cred=bool(x.cred))
for an, fn in [("C1_poisson_lognormal", "S41_part_C1_poisson_lognormal.csv"), ("C2_rw2_year", "S41_part_C2_rw2_year.csv"), ("C3_ar1_year", "S41_part_C3_ar1_year.csv"), ("C4_sido_year_iid", "S41_part_C4_sido_year_iid.csv"),
               ("D1_spatial_plus", "S41_part_D1_spatial_plus.csv"), ("E1_lag1", "S41_part_E1_lag1.csv"), ("E2_lag2", "S41_part_E2_lag2.csv"), ("parsimonious", "S50_parsimonious.csv"),
               ("RSR", "S45_extra_RSR.csv"), ("drop_boundary", "S45_extra_drop_boundary.csv")]:
    _pick(rd(fn), an)
_rs = rd("S45_extra_RSR.csv")
if _rs is not None: r2["RSR_all"] = {x["cov"].replace("ext__", "").replace("walking_practice_rate", "walking_rate").replace("walking_practice_rate", "walking_rate"): dict(IRR=float(x.IRR), lo=float(x.lo), hi=float(x.hi), cred=bool(x.cred)) for _, x in _rs.iterrows()}
_pa = rd("S50_parsimonious.csv")
if _pa is not None: r2["parsimonious_WAIC"] = float(_pa.WAIC.iloc[0])
bw = rd("S41_part_bw_twoway.csv")
if bw is not None:
    for k in K3:
        for part in ("between", "within"):
            x = bw[bw["cov"] == f"{k}__{part}"]
            if len(x): x = x.iloc[0]; r2.setdefault(f"bw_{part}", {})[k.replace("ext__", "").replace("walking_practice_rate", "walking_rate")] = dict(IRR=float(x.IRR), lo=float(x.lo), hi=float(x.hi), cred=bool(x.cred))
lo_ = rd("S41_leaveout_ranges.csv")
if lo_ is not None:
    for x in lo_[lo_["cov"].isin(K3)].itertuples(): r2.setdefault("leaveout_" + x.set, {})[x.cov.replace("ext__", "").replace("walking_practice_rate", "walking_rate")] = dict(n=int(x.n), kept=int(x.n_cred_same_sign))
ev = rd("S41_evalues.csv")
if ev is not None: r2["evalue"] = {x.cov.replace("ext__", "").replace("walking_practice_rate", "walking_rate"): dict(point=float(x.E_point), limit=float(x.E_limit)) for x in ev.itertuples()}
rv = {}
for f in sorted(glob.glob(os.path.join(R, "S44_reverse_*.csv"))):
    d = pd.read_csv(f); an = os.path.basename(f)[12:-4]
    rv[an] = {key(x.cov): dict(IRR=float(x.IRR), lo=float(x.lo), hi=float(x.hi), cred=bool(x.cred), WAIC=float(x.WAIC)) for x in d.itertuples() if not str(x.cov).startswith("(")}
r2["reverse"] = rv; N["robust2"] = r2
out = os.path.join(H, "numbers_pneu.json"); json.dump(N, open(out, "w"), ensure_ascii=False, indent=1)
ins = [os.path.join(H, "panel_PNEU_main.csv"), os.path.join(H, "sets_PNEU_main.json")] + sorted(glob.glob(os.path.join(R, "*.csv")))
json.dump({os.path.relpath(p, H): hashlib.sha256(open(p, "rb").read()).hexdigest() for p in ins} | {"numbers_pneu.json": hashlib.sha256(open(out, "rb").read()).hexdigest()},
          open(os.path.join(H, "results_signature.json"), "w"), indent=1)
print("keys", list(N), "| multiverse", "multiverse" in N, "| sens", list(sens))
