#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
01_main_analysis.py

Primary and sensitivity analyses for:
  "Culture-negative early-onset sepsis is treated four times longer in a
   Chinese NICU than in a US cohort: a two-database comparison"

Inputs (produced by the SQL scripts in ../sql/):
  --pic   pic_analysis.csv       admission-level cohort, PIC database
  --m3    mimic3_analysis.csv    admission-level cohort, MIMIC-III v1.4
  --pic-intervals   (optional)   pic_intervals.csv    prescription intervals
  --m3-intervals    (optional)   mimic3_intervals.csv prescription intervals

Expected columns in the analysis datasets
  hadm_id, age_days, male, lbw, rds, culture_positive, died, duration_days
  0/1 for male, lbw, rds, culture_positive, died.

The script prints every number quoted in the manuscript (Table 2, Table 4,
Table 5 and the Results).  It does not write files except stdout.

Requires: pandas, numpy, scipy, statsmodels, scikit-learn
"""
import argparse
import math

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import NearestNeighbors


# ----------------------------------------------------------------------------
# elementary statistics
# ----------------------------------------------------------------------------
def rr_ci(a, n1, c, n2):
    """Risk ratio with Wald 95% CI on the log scale."""
    p1, p2 = a / n1, c / n2
    rr = p1 / p2
    se = math.sqrt(1 / a - 1 / n1 + 1 / c - 1 / n2)
    lo, hi = math.exp(math.log(rr) - 1.96 * se), math.exp(math.log(rr) + 1.96 * se)
    return rr, lo, hi, p1, p2


def rd_ci(a, n1, c, n2):
    """Absolute risk difference (percentage points) with 95% CI."""
    p1, p2 = a / n1, c / n2
    rd = p1 - p2
    se = math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
    return 100 * rd, 100 * (rd - 1.96 * se), 100 * (rd + 1.96 * se)


def evalue(rr):
    """E-value for a risk ratio (VanderWeele & Ding, 2017)."""
    if rr < 1:
        rr = 1 / rr
    return rr + math.sqrt(rr * (rr - 1))


def smd(a, b):
    """Standardised mean difference (binary or continuous)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if set(np.unique(a)) <= {0, 1} and set(np.unique(b)) <= {0, 1}:
        p1, p2 = a.mean(), b.mean()
        den = math.sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / 2)
    else:
        den = math.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
    return (a.mean() - b.mean()) / den if den > 0 else float("nan")


def describe_group(df, label):
    d = df["duration_days"]
    n = len(df)
    over = int((d > 7).sum())
    print(f"  {label:<34s} n={n:5d}  median={d.median():5.1f} "
          f"(IQR {d.quantile(.25):.1f}-{d.quantile(.75):.1f})  "
          f">7 d: {over}/{n} = {100 * over / n:5.1f}%")
    return dict(n=n, median=d.median(), q1=d.quantile(.25), q3=d.quantile(.75),
                over7=over, pct=100 * over / n)


# ----------------------------------------------------------------------------
# union of prescription intervals
# ----------------------------------------------------------------------------
def union_days(csv_path):
    """Merge prescription intervals per admission; return Series hadm_id -> days.

    Only intervals with both dates present and end > start are used, matching
    the definition in the Methods ("days covered by a prescription")."""
    iv = pd.read_csv(csv_path)
    iv["s"] = pd.to_datetime(iv["start_date"], errors="coerce")
    iv["e"] = pd.to_datetime(iv["end_date"], errors="coerce")
    iv = iv.dropna(subset=["s", "e"])
    iv = iv[iv["e"] > iv["s"]]
    out = {}
    for hadm, g in iv.groupby("hadm_id"):
        rows = sorted(zip(g["s"], g["e"]))
        total = 0.0
        cs, ce = rows[0]
        for s, e in rows[1:]:
            if s <= ce:
                ce = max(ce, e)
            else:
                total += (ce - cs).total_seconds()
                cs, ce = s, e
        total += (ce - cs).total_seconds()
        out[hadm] = total / 86400.0
    return pd.Series(out, name="union_days")


# ----------------------------------------------------------------------------
# main analysis
# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pic", required=True, help="pic_analysis.csv")
    ap.add_argument("--m3", required=True, help="mimic3_analysis.csv")
    ap.add_argument("--pic-intervals", default=None)
    ap.add_argument("--m3-intervals", default=None)
    args = ap.parse_args()

    pic = pd.read_csv(args.pic); pic["cohort"] = "CN"
    m3 = pd.read_csv(args.m3);   m3["cohort"] = "US"
    d = pd.concat([pic, m3], ignore_index=True)
    d["cn"] = (d["cohort"] == "CN").astype(int)
    d["pos"] = d["culture_positive"].astype(int)
    d["over7"] = (d["duration_days"] > 7).astype(int)
    d["d_clip"] = d["duration_days"].clip(lower=0)
    d["logd"] = np.log1p(d["d_clip"])

    print("=" * 78)
    print("COHORTS (admitted <=3 days, >=1 systemic antimicrobial, valid dates)")
    print("=" * 78)
    for coh in ("CN", "US"):
        s = d[d["cohort"] == coh]
        print(f"{coh}: n={len(s)}  culture-negative={int((s.pos == 0).sum())}  "
              f"culture-positive={int((s.pos == 1).sum())}  "
              f"died={int(s.died.sum())}")

    # ---------------------------------------------------------------- primary
    print("\n" + "=" * 78)
    print("PRIMARY COMPARISON: CULTURE-NEGATIVE INFANTS")
    print("=" * 78)
    neg = d[d.pos == 0]
    cn, us = neg[neg.cn == 1], neg[neg.cn == 0]
    describe_group(us, "US (MIMIC-III)")
    describe_group(cn, "Chinese (PIC)")
    a, n1 = cn.over7.sum(), len(cn)
    c, n2 = us.over7.sum(), len(us)
    rr, lo, hi, p1, p2 = rr_ci(a, n1, c, n2)
    rd, rdl, rdh = rd_ci(a, n1, c, n2)
    tab = np.array([[a, n1 - a], [c, n2 - c]])
    chi2 = stats.chi2_contingency(tab, correction=False)
    mwu = stats.mannwhitneyu(cn.duration_days, us.duration_days, alternative="two-sided")
    print(f"  >7 d: {a}/{n1} ({100*p1:.1f}%) vs {c}/{n2} ({100*p2:.1f}%)")
    print(f"  risk ratio {rr:.2f} (95% CI {lo:.2f}-{hi:.2f}); chi-square p = {chi2.pvalue:.3g}")
    print(f"  risk difference {rd:.1f} pp (95% CI {rdl:.1f} to {rdh:.1f})")
    print(f"  Mann-Whitney p = {mwu.pvalue:.3g}")
    print(f"  E-value for the risk ratio: {evalue(rr):.2f} (lower CI limit: {evalue(lo):.2f})")

    # culture-positive
    print("\n" + "=" * 78)
    print("CULTURE-POSITIVE INFANTS")
    print("=" * 78)
    pos = d[d.pos == 1]
    cn, us = pos[pos.cn == 1], pos[pos.cn == 0]
    describe_group(us, "US (MIMIC-III)")
    describe_group(cn, "Chinese (PIC)")
    a2, m1 = cn.over7.sum(), len(cn)
    c2, m2 = us.over7.sum(), len(us)
    rr2, lo2, hi2, p1b, p2b = rr_ci(a2, m1, c2, m2)
    chi2b = stats.chi2_contingency(np.array([[a2, m1 - a2], [c2, m2 - c2]]), correction=False)
    mwub = stats.mannwhitneyu(cn.duration_days, us.duration_days, alternative="two-sided")
    print(f"  >7 d: {a2}/{m1} ({100*p1b:.1f}%) vs {c2}/{m2} ({100*p2b:.1f}%)")
    print(f"  risk ratio {rr2:.2f} (95% CI {lo2:.2f}-{hi2:.2f}); chi-square p = {chi2b.pvalue:.3g}")
    print(f"  Mann-Whitney p = {mwub.pvalue:.3g}")

    # ---------------------------------------------------------------- interaction
    print("\n" + "=" * 78)
    print("COHORT x CULTURE INTERACTION")
    print("=" * 78)
    X = sm.add_constant(d[["cn", "pos"]])
    X["cn_pos"] = X["cn"] * X["pos"]
    m_int = sm.Logit(d.over7, X).fit(disp=0)
    ci = m_int.conf_int().loc["cn_pos"]
    print(f"  logistic(>7 d): interaction OR {np.exp(m_int.params.cn_pos):.2f} "
          f"(95% CI {np.exp(ci[0]):.2f}-{np.exp(ci[1]):.2f}), p = {m_int.pvalues.cn_pos:.3g}")
    m_no = sm.Logit(d.over7, sm.add_constant(d[["cn", "pos"]])).fit(disp=0)
    lr = 2 * (m_int.llf - m_no.llf)
    print(f"  likelihood-ratio p = {stats.chi2.sf(lr, 1):.3g}")

    m_ols = smf.ols("d_clip ~ cn*pos", data=d).fit()
    ci = m_ols.conf_int().loc["cn:pos"]
    print(f"  linear model (days): interaction {m_ols.params['cn:pos']:.1f} d "
          f"(95% CI {ci[0]:.1f} to {ci[1]:.1f}), p = {m_ols.pvalues['cn:pos']:.3g}")
    m_log = smf.ols("logd ~ cn*pos", data=d).fit()
    ci = m_log.conf_int().loc["cn:pos"]
    print(f"  log(days+1) model: beta {m_log.params['cn:pos']:.2f} "
          f"(95% CI {ci[0]:.2f} to {ci[1]:.2f}), p = {m_log.pvalues['cn:pos']:.3g}")
    mq = sm.QuantReg(d.d_clip, X).fit(q=0.5)
    ciq = mq.conf_int().loc["cn_pos"]
    print(f"  median regression: interaction {mq.params['cn_pos']:.1f} d "
          f"(95% CI {ciq[0]:.1f} to {ciq[1]:.1f}), p = {mq.pvalues['cn_pos']:.3g}")

    # ---------------------------------------------------------------- sensitivity
    print("\n" + "=" * 78)
    print("SENSITIVITY ANALYSES (culture-negative infants)")
    print("=" * 78)

    def fast_row(df, label):
        n = df[df.cn == 1]; u = df[df.cn == 0]
        if len(n) == 0 or len(u) == 0:
            print(f"  {label:<24s} not estimable"); return
        print(f"  {label:<24s} CN n={len(n):4d} med {n.duration_days.median():5.1f} "
              f">7 d {100*(n.duration_days>7).mean():5.1f}% | "
              f"US n={len(u):4d} med {u.duration_days.median():5.1f} "
              f">7 d {100*(u.duration_days>7).mean():5.1f}%")

    nn = neg[neg.died == 0]
    fast_row(nn, "excluding in-hospital deaths")
    fast_row(neg[neg.age_days <= 1], "age 0-1 day")
    fast_row(neg[neg.age_days > 1], "age 2-3 days")

    # union of prescription intervals
    if args.pic_intervals and args.m3_intervals:
        # hadm_id is only unique within a database: attach per cohort
        parts = []
        for coh, path in (("CN", args.pic_intervals), ("US", args.m3_intervals)):
            u = union_days(path).rename("union_days").reset_index()
            u.columns = ["hadm_id", "union_days"]
            sub = d[d["cohort"] == coh].merge(u, on="hadm_id", how="left")
            sub["union_days"] = sub["union_days"].fillna(0.0)
            parts.append(sub)
        d = pd.concat(parts, ignore_index=True)
        print("\n" + "=" * 78)
        print("SENSITIVITY: UNION OF PRESCRIPTION INTERVALS (replaces span)")
        print("=" * 78)
        du = d.copy()
        du["span_backup"] = du["duration_days"]
        du["duration_days"] = du["union_days"]
        negu = du[du.pos == 0]
        cn_u, us_u = negu[negu.cn == 1], negu[negu.cn == 0]
        describe_group(us_u, "US, culture-negative")
        describe_group(cn_u, "Chinese, culture-negative")
        a, n1 = int((cn_u.duration_days > 7).sum()), len(cn_u)
        c, n2 = (us_u.duration_days > 7).sum(), len(us_u)
        rr3, lo3, hi3, _, _ = rr_ci(a, n1, c, n2)
        print(f"  RR {rr3:.2f} (95% CI {lo3:.2f}-{hi3:.2f})")
        posu = du[du.pos == 1]
        cn_p, us_p = posu[posu.cn == 1], posu[posu.cn == 0]
        describe_group(us_p, "US, culture-positive")
        describe_group(cn_p, "Chinese, culture-positive")
        a, n1 = (cn_p.duration_days > 7).sum(), len(cn_p)
        c, n2 = (us_p.duration_days > 7).sum(), len(us_p)
        rr4, lo4, hi4, _, _ = rr_ci(a, n1, c, n2)
        print(f"  RR {rr4:.2f} (95% CI {lo4:.2f}-{hi4:.2f})")
        du["over7u"] = (du.duration_days > 7).astype(int)
        Xu = sm.add_constant(du[["cn", "pos"]]); Xu["cn_pos"] = Xu["cn"] * Xu["pos"]
        mu = sm.Logit(du.over7u, Xu).fit(disp=0)
        print(f"  interaction OR {np.exp(mu.params.cn_pos):.2f} "
              f"(95% CI {np.exp(mu.conf_int().loc['cn_pos'][0]):.2f}-"
              f"{np.exp(mu.conf_int().loc['cn_pos'][1]):.2f}), p = {mu.pvalues.cn_pos:.3g}")

    # ---------------------------------------------------------------- PSM / IPTW
    print("\n" + "=" * 78)
    print("PROPENSITY-SCORE MATCHING AND IPTW (culture-negative subgroup)")
    print("=" * 78)
    covs = ["age_days", "male", "lbw", "rds"]
    neg = neg.reset_index(drop=True)
    lr = LogisticRegression(max_iter=3000).fit(neg[covs].values, neg.cn.values)
    ps = lr.predict_proba(neg[covs].values)[:, 1]
    neg["ps"] = ps
    neg["lps"] = np.log(ps / (1 - ps))
    t, cdf = neg[neg.cn == 1].copy(), neg[neg.cn == 0].copy()
    print("  SMD before matching:",
          {v: round(smd(neg.loc[neg.cn == 1, v], neg.loc[neg.cn == 0, v]), 3) for v in covs})
    cal = 0.2 * t["lps"].std()
    nn_model = NearestNeighbors(n_neighbors=1).fit(cdf[["lps"]].values)
    dist, idx = nn_model.kneighbors(t[["lps"]].values)
    ok = dist.ravel() <= cal
    tm = t[ok]
    cm = cdf.iloc[idx.ravel()[ok]]
    m = pd.concat([tm, cm])
    print(f"  matched {len(tm)} pairs (caliper {cal:.3f} SD of logit PS)")
    print("  SMD after matching:",
          {v: round(smd(m.loc[m.cn == 1, v], m.loc[m.cn == 0, v]), 3) for v in covs})
    a, n1 = tm.over7.sum(), len(tm)
    c, n2 = cm.over7.sum(), len(cm)
    rr5, lo5, hi5, _, _ = rr_ci(a, n1, c, n2)
    print(f"  matched: CN {a}/{n1} = {100*a/n1:.1f}% (median {tm.duration_days.median():.1f} d) vs "
          f"US {c}/{n2} = {100*c/n2:.1f}% (median {cm.duration_days.median():.1f} d)")
    print(f"  matched RR {rr5:.2f} (95% CI {lo5:.2f}-{hi5:.2f})")

    p = neg.ps.clip(0.02, 0.98)
    neg["w"] = np.where(neg.cn == 1, 1 / p, 1 / (1 - p))
    neg["w"] = neg.w.clip(upper=neg.w.quantile(0.99))
    wmean = lambda x, w: float(np.average(x, weights=w))
    pa = wmean(neg.loc[neg.cn == 1, "over7"], neg.loc[neg.cn == 1, "w"])
    pb = wmean(neg.loc[neg.cn == 0, "over7"], neg.loc[neg.cn == 0, "w"])
    print(f"  IPTW: weighted >7 d CN {100*pa:.1f}% vs US {100*pb:.1f}%; "
          f"weighted RR {pa/pb:.2f}")

    print("\nDone.")


if __name__ == "__main__":
    main()
