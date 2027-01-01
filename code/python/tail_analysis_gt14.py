#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Tail analysis: very prolonged (>=14 d, >14 d) empirical antibiotic courses.

Extension of the primary >7 d comparison in:
  "Culture-negative early-onset sepsis is treated four times longer in a
   Chinese NICU than in a US cohort".

Reads the same admission-level analysis datasets as 01_main_analysis.py.
Prints all numbers and optionally writes a summary CSV.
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


def rr_ci(a, n1, c, n2):
    p1, p2 = a / n1, c / n2
    if a == 0 or c == 0:
        # Haldane-Anscombe 0.5 correction when a cell is zero
        aa, cc = a + 0.5, c + 0.5
        n1h, n2h = n1 + 1, n2 + 1
        rr = (aa / n1h) / (cc / n2h)
        se = math.sqrt(1 / aa - 1 / n1h + 1 / cc - 1 / n2h)
        lo, hi = math.exp(math.log(rr) - 1.96 * se), math.exp(math.log(rr) + 1.96 * se)
        return rr, lo, hi, p1, p2, True
    rr = p1 / p2
    se = math.sqrt(1 / a - 1 / n1 + 1 / c - 1 / n2)
    lo, hi = math.exp(math.log(rr) - 1.96 * se), math.exp(math.log(rr) + 1.96 * se)
    return rr, lo, hi, p1, p2, False


def rd_ci(a, n1, c, n2):
    p1, p2 = a / n1, c / n2
    rd = p1 - p2
    se = math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
    return 100 * rd, 100 * (rd - 1.96 * se), 100 * (rd + 1.96 * se)


def evalue(rr):
    if rr < 1:
        rr = 1 / rr
    return rr + math.sqrt(rr * (rr - 1))


def smd(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if set(np.unique(a)) <= {0, 1} and set(np.unique(b)) <= {0, 1}:
        p1, p2 = a.mean(), b.mean()
        den = math.sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / 2)
    else:
        den = math.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
    return (a.mean() - b.mean()) / den if den > 0 else float("nan")


def union_days(csv_path):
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


def compare_two(df, thresh, label, out_rows):
    """Compare CN vs US at a given duration threshold within df."""
    cn = df[(df.pos == 0) & (df.cn == 1)]
    us = df[(df.pos == 0) & (df.cn == 0)]
    a, n1 = int((cn.duration_days > thresh).sum()), len(cn)
    c, n2 = int((us.duration_days > thresh).sum()), len(us)
    rr, lo, hi, p1, p2, corr = rr_ci(a, n1, c, n2)
    rd, rdl, rdh = rd_ci(a, n1, c, n2)
    tab = np.array([[a, n1 - a], [c, n2 - c]])
    chi2 = stats.chi2_contingency(tab, correction=False)
    fisher = stats.fisher_exact(tab)
    ev = evalue(rr)
    tag = " [0.5 corr]" if corr else ""
    print(f"  {label:<26s} CN {a:4d}/{n1:4d} = {100*p1:5.1f}%  vs  "
          f"US {c:4d}/{n2:4d} = {100*p2:5.1f}%  |  RR {rr:5.2f} "
          f"({lo:.2f}-{hi:.2f})  RD {rd:5.1f} pp  chi2 p={chi2.pvalue:.3g} "
          f"Fisher p={fisher.pvalue:.3g}  E-value={ev:.2f}{tag}")
    out_rows.append(dict(analysis=label, cohort_CN_n=n1, CN_events=a, CN_pct=round(100*p1, 1),
                         cohort_US_n=n2, US_events=c, US_pct=round(100*p2, 1),
                         RR=round(rr, 2), RR_lo=round(lo, 2), RR_hi=round(hi, 2),
                         RD_pp=round(rd, 1), RD_lo=round(rdl, 1), RD_hi=round(rdh, 1),
                         chi2_p=f"{chi2.pvalue:.3g}", fisher_p=f"{fisher.pvalue:.3g}",
                         E_value=round(ev, 2)))
    return rr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pic", required=True)
    ap.add_argument("--m3", required=True)
    ap.add_argument("--pic-intervals", default=None)
    ap.add_argument("--m3-intervals", default=None)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    pic = pd.read_csv(args.pic); pic["cohort"] = "CN"
    m3 = pd.read_csv(args.m3);   m3["cohort"] = "US"
    d = pd.concat([pic, m3], ignore_index=True)
    d["cn"] = (d["cohort"] == "CN").astype(int)
    d["pos"] = d["culture_positive"].astype(int)
    d["d_clip"] = d["duration_days"].clip(lower=0)
    d["logd"] = np.log1p(d["d_clip"])
    d["over14"] = (d["duration_days"] > 14).astype(int)
    d["ge14"] = (d["duration_days"] >= 14).astype(int)
    rows = []

    print("=" * 96)
    print("TAIL ANALYSIS: PROLONGED COURSES (>14 DAYS) — CULTURE-NEGATIVE PRIMARY")
    print("=" * 96)
    print("A. Threshold gradient (culture-negative, CN vs US)")
    for t in (3, 5, 7, 10, 14, 21, 28):
        compare_two(d, t, f">{t} days", rows)

    print("\nB. >14 d strict vs >=14 d (culture-negative, boundary check)")
    a, n1 = int(d[(d.pos == 0) & (d.cn == 1)].ge14.sum()), int(((d.pos == 0) & (d.cn == 1)).sum())
    c, n2 = int(d[(d.pos == 0) & (d.cn == 0)].ge14.sum()), int(((d.pos == 0) & (d.cn == 0)).sum())
    rr, lo, hi, p1, p2, _ = rr_ci(a, n1, c, n2)
    print(f"  {'>=14 days':<26s} CN {a:4d}/{n1:4d} = {100*p1:5.1f}%  vs  "
          f"US {c:4d}/{n2:4d} = {100*p2:5.1f}%  |  RR {rr:5.2f} ({lo:.2f}-{hi:.2f})")

    print("\nC. Culture-positive comparison at >14 d")
    pos = d[d.pos == 1]
    cn, us = pos[pos.cn == 1], pos[pos.cn == 0]
    a2, m1 = int(cn.over14.sum()), len(cn)
    c2, m2 = int(us.over14.sum()), len(us)
    rr2, lo2, hi2, p1b, p2b, _ = rr_ci(a2, m1, c2, m2)
    tab2 = np.array([[a2, m1 - a2], [c2, m2 - c2]])
    print(f"  {'>14 days, culture-positive':<26s} CN {a2:4d}/{m1:4d} = {100*p1b:5.1f}%  vs  "
          f"US {c2:4d}/{m2:4d} = {100*p2b:5.1f}%  |  RR {rr2:5.2f} "
          f"({lo2:.2f}-{hi2:.2f})  Fisher p={stats.fisher_exact(tab2).pvalue:.3g}")
    rows.append(dict(analysis=">14 days (culture-positive)", cohort_CN_n=m1, CN_events=a2,
                     CN_pct=round(100*p1b, 1), cohort_US_n=m2, US_events=c2,
                     US_pct=round(100*p2b, 1), RR=round(rr2, 2), RR_lo=round(lo2, 2),
                     RR_hi=round(hi2, 2), chi2_p=f"{stats.chi2_contingency(tab2, correction=False).pvalue:.3g}",
                     fisher_p=f"{stats.fisher_exact(tab2).pvalue:.3g}"))

    print("\nD. Cohort x culture interaction on >14 d")
    X = sm.add_constant(d[["cn", "pos"]]); X["cn_pos"] = X["cn"] * X["pos"]
    m_int = sm.Logit(d.over14, X).fit(disp=0)
    ci = m_int.conf_int().loc["cn_pos"]
    print(f"  logistic(>14 d): interaction OR {np.exp(m_int.params.cn_pos):.2f} "
          f"(95% CI {np.exp(ci[0]):.2f}-{np.exp(ci[1]):.2f}), p = {m_int.pvalues.cn_pos:.3g}")
    m_no = sm.Logit(d.over14, sm.add_constant(d[["cn", "pos"]])).fit(disp=0)
    lr = 2 * (m_int.llf - m_no.llf)
    print(f"  likelihood-ratio p = {stats.chi2.sf(lr, 1):.3g}")
    m_ols = smf.ols("d_clip ~ cn*pos", data=d).fit()
    print(f"  (ref) linear model (days) interaction {m_ols.params['cn:pos']:.1f} d "
          f"p={m_ols.pvalues['cn:pos']:.3g}")

    print("\nE. Conditional: among >7 d courses, how many exceed 14 d?")
    for label, sub in (("CN culture-negative", d[(d.pos == 0) & (d.cn == 1)]),
                       ("US culture-negative", d[(d.pos == 0) & (d.cn == 0)]),
                       ("CN culture-positive", d[(d.pos == 1) & (d.cn == 1)]),
                       ("US culture-positive", d[(d.pos == 1) & (d.cn == 0)])):
        g7 = sub[sub.duration_days > 7]
        g14 = sub[sub.duration_days > 14]
        print(f"  {label:<24s} >7 d n={len(g7):4d}; of these >14 d: "
              f"{len(g14):4d} ({100*len(g14)/len(g7):5.1f}%); "
              f"median among >7 d = {g7.duration_days.median():.1f} d "
              f"({g7.duration_days.quantile(.25):.1f}-{g7.duration_days.quantile(.75):.1f})")

    print("\nF. Sensitivity (culture-negative, >14 d)")
    neg = d[d.pos == 0]
    nn = neg[neg.died == 0]
    compare_two(nn, 14, "excluding in-hospital deaths", rows)
    compare_two(neg[neg.age_days <= 1], 14, "age 0-1 day", rows)
    compare_two(neg[neg.age_days > 1], 14, "age 2-3 days", rows)
    compare_two(neg[neg.lbw == 1], 14, "LBW subgroup", rows)

    if args.pic_intervals and args.m3_intervals:
        parts = []
        for coh, path in (("CN", args.pic_intervals), ("US", args.m3_intervals)):
            u = union_days(path).rename("union_days").reset_index()
            u.columns = ["hadm_id", "union_days"]
            sub = d[d["cohort"] == coh].merge(u, on="hadm_id", how="left")
            sub["union_days"] = sub["union_days"].fillna(0.0)
            parts.append(sub)
        du = pd.concat(parts, ignore_index=True)
        du["duration_days"] = du["union_days"]
        du["over14"] = (du.duration_days > 14).astype(int)
        print("\nG. Sensitivity: union of prescription intervals (>14 d)")
        compare_two(du, 14, "union-of-intervals >14 d", rows)

    print("\nH. PSM / IPTW on >14 d (culture-negative)")
    covs = ["age_days", "male", "lbw", "rds"]
    neg = neg.reset_index(drop=True)
    lr = LogisticRegression(max_iter=3000).fit(neg[covs].values, neg.cn.values)
    ps = lr.predict_proba(neg[covs].values)[:, 1]
    neg["ps"] = ps; neg["lps"] = np.log(ps / (1 - ps))
    t, cdf = neg[neg.cn == 1].copy(), neg[neg.cn == 0].copy()
    cal = 0.2 * t["lps"].std()
    nn_model = NearestNeighbors(n_neighbors=1).fit(cdf[["lps"]].values)
    dist, idx = nn_model.kneighbors(t[["lps"]].values)
    ok = dist.ravel() <= cal
    tm, cm = t[ok], cdf.iloc[idx.ravel()[ok]]
    m = pd.concat([tm, cm])
    a, n1 = int(tm.over14.sum()), len(tm)
    c, n2 = int(cm.over14.sum()), len(cm)
    rr5, lo5, hi5, p1m, p2m, _ = rr_ci(a, n1, c, n2)
    print(f"  matched {len(tm)} pairs: CN {a}/{n1} = {100*p1m:.1f}% vs "
          f"US {c}/{n2} = {100*p2m:.1f}%  |  matched RR {rr5:.2f} ({lo5:.2f}-{hi5:.2f})")
    rows.append(dict(analysis="PSM matched >14 d", cohort_CN_n=n1, CN_events=a,
                     CN_pct=round(100*p1m, 1), cohort_US_n=n2, US_events=c,
                     US_pct=round(100*p2m, 1), RR=round(rr5, 2), RR_lo=round(lo5, 2),
                     RR_hi=round(hi5, 2)))
    p = neg.ps.clip(0.02, 0.98)
    neg["w"] = np.where(neg.cn == 1, 1 / p, 1 / (1 - p))
    neg["w"] = neg.w.clip(upper=neg.w.quantile(0.99))
    wmean = lambda x, w: float(np.average(x, weights=w))
    pa = wmean(neg.loc[neg.cn == 1, "over14"], neg.loc[neg.cn == 1, "w"])
    pb = wmean(neg.loc[neg.cn == 0, "over14"], neg.loc[neg.cn == 0, "w"])
    print(f"  IPTW: weighted >14 d CN {100*pa:.1f}% vs US {100*pb:.1f}%; "
          f"weighted RR {pa/pb:.2f}; E-value {evalue(pa/pb):.2f}")
    rows.append(dict(analysis="IPTW weighted >14 d", CN_pct=round(100*pa, 1),
                     US_pct=round(100*pb, 1), RR=round(pa/pb, 2),
                     E_value=round(evalue(pa/pb), 2)))

    if args.out:
        pd.DataFrame(rows).to_csv(args.out, index=False, encoding="utf-8-sig")
        print(f"\nWrote {args.out}")
    print("\nDone.")


if __name__ == "__main__":
    main()
