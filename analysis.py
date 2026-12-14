"""
Depressive symptoms (PHQ-9) in levothyroxine-treated adults with normal TSH
NHANES 2007-2012 - preliminary analysis

Author: Alae-Eddine Abbassi

Usage:
    1. Download the NHANES .xpt files listed in README.md into the data/ folder
    2. pip install -r requirements.txt
    3. python analysis.py
Outputs are written to results/.
"""
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")
DATA = Path("data")
OUT = Path("results")
OUT.mkdir(exist_ok=True)

TSH_LO, TSH_HI = 0.34, 5.6  # NHANES laboratory reference range (mIU/L)
CYCLES = "EFG"              # 2007-2008, 2009-2010, 2011-2012


def read(name):
    return pd.read_sas(DATA / f"{name}.xpt", format="xport", encoding="latin1")


# ---------------------------------------------------------------- data
rows = []
for c in CYCLES:
    dm = read(f"DEMO_{c}")[["SEQN", "RIDAGEYR", "RIAGENDR", "WTMEC2YR", "SDMVPSU", "SDMVSTRA"]]
    th = read(f"THYROD_{c}")
    # 2007-2008: thyroid profile on the full MEC sample (MEC weights);
    # 2009-2012: subsample with its own weights (WTSA2YR)
    if "WTSA2YR" in th:
        th = th.rename(columns={"WTSA2YR": "W"})
    else:
        th = th.merge(dm[["SEQN", "WTMEC2YR"]], on="SEQN").rename(columns={"WTMEC2YR": "W"})
    rx = read(f"RXQ_RX_{c}")
    drug = rx["RXDDRUG"].fillna("").str.upper()
    lt4 = set(rx.SEQN[drug.str.contains("LEVOTHYROXINE")])
    other = set(rx.SEQN[drug.str.contains("LIOTHYRONINE|THYROID|LIOTRIX")]) - lt4
    x = (th.merge(dm, on="SEQN")
           .merge(read(f"DPQ_{c}"), on="SEQN", how="left")
           .merge(read(f"MCQ_{c}"), on="SEQN", how="left", suffixes=("", "_m")))
    x["cycle"] = c
    x["LT4"] = x.SEQN.isin(lt4)
    x["otherTH"] = x.SEQN.isin(other)
    rows.append(x)

X = pd.concat(rows, ignore_index=True)
X = X[X.LBXTSH1.notna() & (X.W > 0)].copy()
X["W3"] = X.W / 3  # combine 3 cycles

items = [f"DPQ0{i}0" for i in range(1, 10)]
X["PHQ9"] = X[items].where(X[items] <= 3).sum(axis=1, min_count=9)
X["dep"] = (X.PHQ9 >= 10).astype(float).where(X.PHQ9.notna())
X["thyr_selfrep"] = X.MCQ160M == 1

# ---------------------------------------------------------------- table 1: TSH among LT4 users
def wpct(mask, w):
    return 100 * w[mask].sum() / w.sum()

t1 = []
for label, sub in [("12+ y", X), ("adults 20+", X[X.RIDAGEYR >= 20])]:
    lt = sub[sub.LT4]
    t1.append([label, "with TSH", len(sub), 100.0])
    t1.append([label, "on levothyroxine", len(lt), wpct(sub.LT4, sub.W3)])
    for name, (lo, hi) in {"0.34-5.6": (0.34, 5.6), "0.45-4.5": (0.45, 4.5)}.items():
        t = lt.LBXTSH1
        for g, m in [("low", t < lo), ("normal", (t >= lo) & (t <= hi)), ("high", t > hi)]:
            t1.append([label, f"LT4, TSH {g} [{name}]", int(m.sum()), wpct(m, lt.W3)])
pd.DataFrame(t1, columns=["population", "group", "n", "weighted %"]).round(1) \
  .to_csv(OUT / "table1_levothyroxine_TSH.csv", index=False)

# ---------------------------------------------------------------- analysis sample
A = X[(X.RIDAGEYR >= 20) & ~X.otherTH].copy()
norm = (A.LBXTSH1 >= TSH_LO) & (A.LBXTSH1 <= TSH_HI)
A["grp"] = np.select([A.LT4 & norm, ~A.LT4 & norm], ["LT4", "ctrl"], "other")
A = A[A.grp != "other"].copy()
A["T"] = (A.grp == "LT4").astype(int)
A["female"] = (A.RIAGENDR == 2).astype(int)
A["psu"] = A.SDMVSTRA.astype(int) * 10 + A.SDMVPSU.astype(int)
A["w"] = A.W3 / A.W3.mean()

COV = "RIDAGEYR + I(RIDAGEYR**2) + female + C(cycle)"


def logit(df, y):
    m = smf.glm(f"{y} ~ T + {COV}", df, family=sm.families.Binomial(), var_weights=df.w) \
           .fit(cov_type="cluster", cov_kwds={"groups": df.psu})
    lo, hi = np.exp(m.conf_int().loc["T"])
    return np.exp(m.params["T"]), lo, hi, m.pvalues["T"]


def wmean(s, w):
    m = s.notna()
    return np.average(s[m], weights=w[m])


# ---------------------------------------------------------------- table 2: PHQ-9 total
t2 = []
for label, df in [("main", A),
                  ("sensitivity: controls without self-reported thyroid problem",
                   A[(A["T"] == 1) | ~A.thyr_selfrep])]:
    df = df.dropna(subset=["PHQ9"])
    for g, gl in [(1, "LT4, normal TSH"), (0, "controls")]:
        s = df[df["T"] == g]
        t2.append([label, gl, len(s), wmean(s.PHQ9, s.W3), 100 * wmean(s.dep, s.W3),
                   None, None, None, None])
    orv, lo, hi, p = logit(df, "dep")
    t2.append([label, "adjusted OR, PHQ-9 >= 10", None, None, None, orv, lo, hi, p])
pd.DataFrame(t2, columns=["analysis", "group", "n", "mean PHQ-9 (weighted)",
                          "% PHQ-9>=10 (weighted)", "OR", "CI95 low", "CI95 high", "p"]) \
  .round(3).to_csv(OUT / "table2_PHQ9_total.csv", index=False)

# ---------------------------------------------------------------- table 3: PHQ-9 items
labels = {"DPQ010": "1 Anhedonia", "DPQ020": "2 Depressed mood", "DPQ030": "3 Sleep",
          "DPQ040": "4 Fatigue / low energy", "DPQ050": "5 Appetite",
          "DPQ060": "6 Self-worth", "DPQ070": "7 Concentration",
          "DPQ080": "8 Psychomotor", "DPQ090": "9 Thoughts of death"}
t3 = []
for it, lab in labels.items():
    v = A[it].where(A[it] <= 3)
    for thr, tl in [(1, ">= several days"), (2, ">= more than half the days")]:
        df = A[v.notna()].copy()
        df["y"] = (v[v.notna()] >= thr).astype(int)
        pt = 100 * wmean(df.y[df["T"] == 1], df.W3[df["T"] == 1])
        pc = 100 * wmean(df.y[df["T"] == 0], df.W3[df["T"] == 0])
        orv, lo, hi, p = logit(df, "y")
        t3.append([lab, tl, int((df["T"] == 1).sum()), pt, pc, orv, lo, hi, p])
R = pd.DataFrame(t3, columns=["item", "threshold", "n LT4", "% LT4", "% controls",
                              "OR", "CI95 low", "CI95 high", "p"])
# Benjamini-Hochberg FDR
k = len(R); o = np.argsort(R.p.values)
q = R.p.values[o] * k / np.arange(1, k + 1)
q = np.minimum.accumulate(q[::-1])[::-1]
R["p FDR"] = np.empty(k); R.loc[o, "p FDR"] = np.minimum(q, 1)
R.round(3).to_csv(OUT / "table3_PHQ9_items.csv", index=False)

print("Done. Tables written to", OUT.resolve())
