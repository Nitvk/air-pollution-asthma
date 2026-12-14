"""County-level fine particulate pollution (PM2.5) vs adult asthma prevalence.

Data
  data/pm25_annual.json  CDC Tracking Network / EPA Downscaler, county-year mean of daily
                         population-weighted PM2.5, 2018-2022 (dataset 53mz-4zqd, aggregated by SoQL)
  data/pm25_bad.json     count of days per county-year with daily PM2.5 > 35 ug/m3 (EPA 24-h standard)
  data/places.csv        CDC PLACES 2025 release (BRFSS 2023), age-adjusted county prevalence of
                         current asthma, COPD, smoking, obesity (dataset swc5-untb)
Run: .venv/bin/python analysis.py
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

ROOT = Path(__file__).parent
DATA, OUT = ROOT / "data", ROOT / "output"
OUT.mkdir(exist_ok=True)

# ---- pollution ----
pm = pd.DataFrame(json.load(open(DATA / "pm25_annual.json")))
pm["fips"] = pm.statefips.astype(int) * 1000 + pm.countyfips.astype(int)
pm["mean_pm"] = pm.mean_pm.astype(float)
bad = pd.DataFrame(json.load(open(DATA / "pm25_bad.json")))
bad["fips"] = bad.statefips.astype(int) * 1000 + bad.countyfips.astype(int)
bad["baddays"] = bad.baddays.astype(int)
pm = pm.merge(bad[["year", "fips", "baddays"]], on=["year", "fips"], how="left").fillna({"baddays": 0})
yearly = pm.groupby("year").agg(counties=("fips", "nunique"), mean_pm=("mean_pm", "mean"),
                                county_bad_days=("baddays", "sum")).reset_index()
cty = pm.groupby("fips").agg(pm25=("mean_pm", "mean"), bad_days=("baddays", "mean"),
                             years=("year", "nunique")).reset_index()
cty = cty[cty.years == 5]

# ---- health ----
pl = pd.read_csv(DATA / "places.csv", dtype={"locationid": str})
pl = pl[pl.datavaluetypeid == "AgeAdjPrv"]
hw = pl.pivot_table(index=["locationid", "stateabbr", "locationname", "totalpopulation"],
                    columns="measureid", values="data_value").reset_index()
hw["fips"] = hw.locationid.astype(int)
hw = hw.rename(columns={"CASTHMA": "asthma", "COPD": "copd", "CSMOKING": "smoking", "OBESITY": "obesity"})

df = cty.merge(hw, on="fips", how="inner").dropna(subset=["asthma", "smoking", "obesity", "pm25"])
df["any_bad"] = df.bad_days > 0
df.to_csv(OUT / "merged_counties.csv", index=False)

R = {"n_counties": len(df), "n_states": df.stateabbr.nunique(),
     "pm_counties": len(cty), "places_counties": len(hw), "population": int(df.totalpopulation.sum())}
R["describe"] = df[["pm25", "bad_days", "asthma", "copd", "smoking", "obesity"]].describe().round(2).to_dict()
R["share_any_bad"] = round(df.any_bad.mean(), 3)

# correlations
for x in ["pm25", "bad_days"]:
    for y in ["asthma", "copd"]:
        r, p = stats.pearsonr(df[x], df[y]); rho, ps = stats.spearmanr(df[x], df[y])
        R[f"corr_{x}_{y}"] = {"pearson_r": round(r, 3), "p": p, "spearman": round(rho, 3), "p_s": ps}
for c in ["smoking", "obesity"]:
    R[f"corr_{c}_asthma"] = round(stats.pearsonr(df[c], df.asthma)[0], 3)
    R[f"corr_{c}_pm25"] = round(stats.pearsonr(df[c], df.pm25)[0], 3)

# regressions, SEs clustered by state
def fit(formula, data=df):
    m = smf.ols(formula, data=data).fit(cov_type="cluster", cov_kwds={"groups": data.stateabbr})
    return m

models = {
    "m1_pm": "asthma ~ pm25",
    "m2_pm_adj": "asthma ~ pm25 + smoking + obesity",
    "m3_pm_state": "asthma ~ pm25 + smoking + obesity + C(stateabbr)",
    "m4_bad_adj": "asthma ~ bad_days + smoking + obesity",
    "m5_bad_state": "asthma ~ bad_days + smoking + obesity + C(stateabbr)",
    "c1_copd_adj": "copd ~ pm25 + smoking + obesity",
    "c2_copd_state": "copd ~ pm25 + smoking + obesity + C(stateabbr)",
}
R["models"] = {}
for k, f in models.items():
    m = fit(f); term = "bad_days" if "bad_days" in f else "pm25"
    lo, hi = m.conf_int().loc[term]
    R["models"][k] = {"formula": f, "term": term, "coef": round(m.params[term], 4),
                      "ci": [round(lo, 4), round(hi, 4)], "p": float(m.pvalues[term]),
                      "r2": round(m.rsquared, 3), "n": int(m.nobs),
                      "smoking": round(m.params.get("smoking", np.nan), 4),
                      "obesity": round(m.params.get("obesity", np.nan), 4)}

# sensitivity: population-weighted least squares, so large counties count more than tiny rural ones
R["models_wls"] = {}
for k, f in models.items():
    m = smf.wls(f, data=df, weights=df.totalpopulation).fit(cov_type="cluster", cov_kwds={"groups": df.stateabbr})
    term = "bad_days" if "bad_days" in f else "pm25"
    lo, hi = m.conf_int().loc[term]
    R["models_wls"][k] = {"formula": f, "term": term, "coef": round(m.params[term], 4),
                          "ci": [round(lo, 4), round(hi, 4)], "p": float(m.pvalues[term]), "n": int(m.nobs)}

# quintiles of PM2.5
df["pm_q"] = pd.qcut(df.pm25, 5, labels=["Q1 (cleanest)", "Q2", "Q3", "Q4", "Q5 (most polluted)"])
q = df.groupby("pm_q", observed=True).agg(pm_lo=("pm25", "min"), pm_hi=("pm25", "max"), pm_mid=("pm25", "median"),
                                          n=("fips", "count"), asthma=("asthma", "mean"),
                                          asthma_sd=("asthma", "std"), smoking=("smoking", "mean"),
                                          obesity=("obesity", "mean")).reset_index()
q["asthma_ci"] = 1.96 * q.asthma_sd / np.sqrt(q.n)
# adjusted means: residualise asthma on smoking + obesity, add back grand mean
adj = smf.ols("asthma ~ smoking + obesity", data=df).fit()
df["asthma_adj"] = adj.resid + df.asthma.mean()
qa = df.groupby("pm_q", observed=True).agg(asthma_adj=("asthma_adj", "mean"), sd=("asthma_adj", "std"), n=("fips", "count"))
q["asthma_adj"] = qa.asthma_adj.values
q["asthma_adj_ci"] = (1.96 * qa.sd / np.sqrt(qa.n)).values
q.round(3).to_csv(OUT / "quintiles.csv", index=False)
R["quintiles"] = q.round(3).astype({"pm_q": str}).to_dict(orient="records")

# PM2.5 extremes
R["top_pm"] = df.nlargest(5, "pm25")[["locationname", "stateabbr", "pm25", "asthma"]].round(2).to_dict("records")
R["top_bad"] = df.nlargest(5, "bad_days")[["locationname", "stateabbr", "bad_days", "pm25", "asthma"]].round(2).to_dict("records")
R["yearly"] = yearly.round(3).to_dict("records")
yearly.round(3).to_csv(OUT / "yearly.csv", index=False)

# state-level view
st = df.groupby("stateabbr").apply(lambda g: pd.Series({
    "pm25": np.average(g.pm25, weights=g.totalpopulation),
    "asthma": np.average(g.asthma, weights=g.totalpopulation), "n": len(g)}), include_groups=False).reset_index()
st.round(3).to_csv(OUT / "states.csv", index=False)
R["state_corr"] = round(stats.pearsonr(st.pm25, st.asthma)[0], 3)

json.dump(R, open(OUT / "results.json", "w"), indent=2, default=float)

# ---- figures (for the printed report / poster) ----
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.scatter(df.pm25, df.asthma, s=6, alpha=0.25, color="#555")
b = np.polyfit(df.pm25, df.asthma, 1); xs = np.linspace(df.pm25.min(), df.pm25.max(), 50)
ax.plot(xs, np.polyval(b, xs), color="#1f5fbf", lw=2)
ax.set(xlabel="Mean daily PM2.5, 2018–2022 (µg/m³)", ylabel="Adult current asthma, 2023 (%, age-adjusted)",
       title=f"Asthma vs PM2.5 across {len(df):,} U.S. counties (r = {R['corr_pm25_asthma']['pearson_r']})")
fig.tight_layout(); fig.savefig(OUT / "fig1_scatter.png", dpi=200)

fig, ax = plt.subplots(figsize=(7, 4.5)); x = np.arange(5)
ax.errorbar(x - 0.08, q.asthma, yerr=q.asthma_ci, fmt="o", color="#999", label="Raw mean")
ax.errorbar(x + 0.08, q.asthma_adj, yerr=q.asthma_adj_ci, fmt="o", color="#1f5fbf", label="Adjusted for smoking & obesity")
ax.set_xticks(x, [f"{s}\n{lo:.1f}–{hi:.1f}" for s, lo, hi in zip(q.pm_q, q.pm_lo, q.pm_hi)], fontsize=8)
ax.set(ylabel="Adult current asthma (%)", title="Asthma prevalence by PM2.5 quintile (95% CI)"); ax.legend(frameon=False)
fig.tight_layout(); fig.savefig(OUT / "fig2_quintiles.png", dpi=200)

fig, ax = plt.subplots(figsize=(7, 3.5))
ax.bar(yearly.year.astype(str), yearly.county_bad_days, color="#999")
ax.set(ylabel="County-days with PM2.5 > 35 µg/m³", title="High-pollution county-days per year")
fig.tight_layout(); fig.savefig(OUT / "fig3_bad_days.png", dpi=200)
print(json.dumps({k: R[k] for k in ["n_counties", "n_states", "pm_counties", "places_counties", "share_any_bad", "state_corr"]}))
print(json.dumps(R["models"], indent=1, default=float))
for k in R:
    if k.startswith("corr"): print(k, R[k])
print(q.round(2).to_string())
print(yearly.round(2).to_string())
print(R["top_bad"]); print(R["describe"]["pm25"]); print(R["describe"]["asthma"])
