#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
03_make_figures.py

Regenerates the four manuscript figures (17 cm width, 600 dpi, PNG + TIFF)
from the numbers reported in the derived tables.  No database or restricted
data are needed.

Output: figures/Figure1_cohort_flow.{png,tiff}
        figures/Figure2_course_duration.{png,tiff}
        figures/Figure3_deescalation.{png,tiff}
        figures/Figure4_crp_timeline.{png,tiff}

Requires: matplotlib, numpy
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "figures")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "axes.edgecolor": "#333333",
    "text.color": "#1a1a1a",
    "axes.labelcolor": "#1a1a1a",
    "xtick.color": "#333333",
    "ytick.color": "#333333",
    "savefig.bbox": None,
})

W = 6.69  # 17 cm
C_CN = "#E8A33D"   # Chinese cohort, amber
C_US = "#4A82C4"   # US cohort, blue
C_CN_L = "#FBEBD0"
C_US_L = "#DCE8F6"


def save(fig, name):
    """Save as 8-bit RGB PNG and TIFF at 600 dpi (MDPI recommends RGB, not RGBA)."""
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=600)
    try:
        fig.savefig(os.path.join(OUT, name + ".tiff"), dpi=600,
                    pil_kwargs={"compression": "tiff_lzw"})
    except Exception as exc:  # PIL may be unavailable
        print("tiff failed:", name, exc)
    plt.close(fig)
    # Convert RGBA (matplotlib default, fully opaque here) to 8-bit RGB in place.
    try:
        from PIL import Image
        for ext, fmt in ((".png", "PNG"), (".tiff", "TIFF")):
            p = os.path.join(OUT, name + ext)
            im = Image.open(p)
            if im.mode == "RGBA":
                rgb = im.convert("RGB")
                kw = {"dpi": (600, 600)}
                if fmt == "TIFF":
                    kw["compression"] = "tiff_lzw"
                rgb.save(p, format=fmt, **kw)
    except Exception as exc:  # PIL optional
        print("rgb conversion failed:", name, exc)
    print("saved", name)


# ---------- Figure 1: cohort flow ----------
def figure1():
    fig = plt.figure(figsize=(W, 3.55))
    ax = fig.add_axes([0.03, 0.02, 0.94, 0.94])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    def box(x, y, w, h, text, fc="#FFFFFF", ec="#666666", fs=7.2, bold=False):
        p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2",
                           linewidth=0.6, edgecolor=ec, facecolor=fc)
        ax.add_patch(p)
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs,
                fontweight="bold" if bold else "normal", linespacing=1.5)

    def arrow(x1, y1, x2, y2):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                     mutation_scale=8, linewidth=0.6, color="#555555",
                                     shrinkA=0, shrinkB=0))

    # Chinese cohort (PIC)
    ax.text(25, 96, "Chinese cohort (PIC, 2010\u20132018)", ha="center", fontsize=8,
            fontweight="bold", color=C_CN)
    box(8, 82, 34, 9, "NICU admissions\nn = 3,214", fc=C_CN_L, ec=C_CN)
    box(8, 64, 34, 9, "With \u22651 systemic antimicrobial\nn = 840")
    box(8, 46, 34, 9, "Valid admission age\nn = 819")
    box(8, 24, 34, 11, "Admitted at \u22643 days of age\nn = 403 (402 with complete dates)",
        fc="#FFF6E8", ec=C_CN, bold=True)
    box(2, 6, 20, 8, "Culture-negative\nn = 356", fc="#FFFFFF", ec=C_CN, fs=7)
    box(24, 6, 20, 8, "Culture-positive\nn = 46", fc="#FFFFFF", ec=C_CN, fs=7)
    for y1, y2 in [(82, 73), (64, 55), (46, 35)]:
        arrow(25, y1, 25, y2)
    arrow(20, 24, 12, 14)
    arrow(30, 24, 34, 14)

    # US cohort (MIMIC-III)
    ax.text(75, 96, "US cohort (MIMIC-III, 2001\u20132012)", ha="center", fontsize=8,
            fontweight="bold", color=C_US)
    box(58, 82, 34, 9, "NICU admissions\nn = 7,992", fc=C_US_L, ec=C_US)
    box(58, 64, 34, 9, "With neonatal antimicrobials\nn = 3,023")
    box(58, 46, 34, 9, "Valid admission age\nn = 3,023")
    box(58, 24, 34, 11, "Admitted at \u22643 days of age\nn = 2,981",
        fc="#EDF4FB", ec=C_US, bold=True)
    box(52, 6, 20, 8, "Culture-negative\nn = 2,862", fc="#FFFFFF", ec=C_US, fs=7)
    box(74, 6, 20, 8, "Culture-positive\nn = 119", fc="#FFFFFF", ec=C_US, fs=7)
    for y1, y2 in [(82, 73), (64, 55), (46, 35)]:
        arrow(75, y1, 75, y2)
    arrow(70, 24, 62, 14)
    arrow(80, 24, 84, 14)

    ax.plot([50, 50], [4, 93], color="#CCCCCC", linewidth=0.5, linestyle=(0, (3, 3)))
    save(fig, "Figure1_cohort_flow")


# ---------- Figure 2: course duration by culture status ----------
def figure2():
    fig, ax = plt.subplots(figsize=(W, 3.15))
    fig.subplots_adjust(left=0.29, right=0.97, top=0.78, bottom=0.20)
    labels = ["Culture-negative\nPIC", "Culture-negative\nMIMIC-III",
              "Culture-positive\nPIC", "Culture-positive\nMIMIC-III"]
    med = [7.9, 2.0, 22.6, 25.0]
    lo = [5.4, 2.0, 10.3, 8.5]
    hi = [15.3, 4.0, 38.2, 45.5]
    y = np.arange(4)[::-1]
    cols = [C_CN, C_US, C_CN, C_US]
    fills = [C_CN_L, C_US_L, C_CN_L, C_US_L]

    err = [np.array(med) - np.array(lo), np.array(hi) - np.array(med)]
    ax.barh(y, med, height=0.55, color=fills, edgecolor=cols, linewidth=0.8)
    ax.errorbar(med, y, xerr=err, fmt="none", ecolor="#555555", elinewidth=0.6,
                capsize=2.5, capthick=0.6)
    # Place median labels above each error bar so numbers never overlap bars or lines
    for yi, m in zip(y, med):
        ax.text(m, yi + 0.36, f"{m:.1f}", ha="center", va="bottom",
                fontsize=7.5, fontweight="bold",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.9))

    ax.axvline(7, color="#B03A3A", linewidth=0.6, linestyle=(0, (4, 3)))
    ax.text(7.35, 4.05, "7-day\nthreshold", fontsize=6.8, color="#B03A3A",
            ha="left", va="bottom",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.9))

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.set_xlim(0, 30)
    ax.set_ylim(-0.55, 4.55)
    ax.set_xlabel("Antimicrobial course duration (days)", fontsize=8)
    ax.set_title("Median (IQR) course duration, infants admitted at \u22643 days of age",
                 fontsize=8, pad=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="both", length=2.5, labelsize=7.5)
    ax.grid(axis="x", color="#DDDDDD", linewidth=0.4, linestyle="-")
    ax.set_axisbelow(True)
    save(fig, "Figure2_course_duration")


# ---------- Figure 3: de-escalation ----------
def figure3():
    fig = plt.figure(figsize=(W, 3.0))
    ax = fig.add_axes([0.02, 0.02, 0.96, 0.96])
    ax.set_xlim(-4.2, 16.2)
    ax.set_ylim(0, 12.5)
    ax.axis("off")

    y1, y2 = 6.9, 3.7
    h = 1.5

    # de-escalated group
    ax.add_patch(Rectangle((0, y1), 6.7, h, facecolor=C_CN_L, edgecolor=C_CN, linewidth=0.8))
    ax.add_patch(Rectangle((6.7, y1), 1.6, h, facecolor="#DFF0E4", edgecolor="#4E8B5F",
                           linewidth=0.8))
    ax.text(3.35, y1 + h / 2, "broad-spectrum", ha="center", va="center", fontsize=7.5)
    ax.text(-0.4, y1 + h / 2, "De-escalated\n(n = 54)", ha="right", va="center", fontsize=7.8,
            fontweight="bold")
    ax.text(8.5, y1 + h / 2, "8.3 d", va="center", fontsize=7.5, fontweight="bold")
    ax.annotate("switch to narrow-spectrum\n(day 6.7)", xy=(6.7, y1 + h),
                xytext=(6.7, y1 + h + 0.75), fontsize=6.6, ha="center", va="bottom",
                color="#4E8B5F",
                arrowprops=dict(arrowstyle="-", linewidth=0.5, color="#555555"))

    # not de-escalated
    ax.add_patch(Rectangle((0, y2), 11.5, h, facecolor=C_CN_L, edgecolor=C_CN, linewidth=0.8))
    ax.text(5.75, y2 + h / 2, "broad-spectrum throughout", ha="center", va="center", fontsize=7.5)
    ax.text(-0.4, y2 + h / 2, "Not de-escalated\n(n = 736)", ha="right", va="center", fontsize=7.8,
            fontweight="bold")
    ax.text(11.9, y2 + h / 2, "11.5 d", va="center", fontsize=7.5, fontweight="bold")

    # time axis
    ax.plot([0, 15], [1.5, 1.5], color="#333333", linewidth=0.6)
    for t in range(0, 15, 2):
        ax.plot([t, t], [1.5, 1.8], color="#333333", linewidth=0.6)
        ax.text(t, 0.75, str(t), ha="center", fontsize=7)
    ax.text(15.4, 0.75, "days", fontsize=7, va="bottom")

    ax.text(0, 11.9, "De-escalation practice in the Chinese cohort (n = 790 treated with tier-3 or "
                    "broader agents)", fontsize=8, fontweight="bold")
    ax.text(0, 10.7, "Only 6.8% ever moved to a narrower agent; in those, the narrower agent began "
                    "a median of 0.0 days before cessation", fontsize=6.8, color="#555555")
    save(fig, "Figure3_deescalation")


# ---------- Figure 4: CRP timeline ----------
def figure4():
    fig = plt.figure(figsize=(W, 2.45))
    ax = fig.add_axes([0.03, 0.02, 0.94, 0.94])
    ax.set_xlim(0, 15)
    ax.set_ylim(0, 10)
    ax.axis("off")

    ax.plot([0.5, 14], [5, 5], color="#333333", linewidth=0.7)

    # antimicrobial course bar
    ax.add_patch(Rectangle((0.5, 5.4), 12.1, 0.5, facecolor=C_CN_L, edgecolor=C_CN, linewidth=0.7))
    ax.text(0.7, 6.15, "Antimicrobial course", fontsize=7, color="#8a5a10")

    # markers
    pts = [(1.9, "CRP <10 mg/L\n(day 1.9)", "#4E8B5F", 7.4),
           (2.6, "CRP peak\n(62.8 h)", "#B03A3A", 3.0),
           (12.6, "Antimicrobials\nstopped", "#333333", 7.4)]
    for x, lab, c, ty in pts:
        ax.plot([x, x], [5, ty - 0.55 if ty > 5 else ty + 0.7], color=c, linewidth=0.6,
                linestyle=(0, (3, 2)) if c == "#B03A3A" else "-")
        ax.plot(x, 5, "o", color=c, markersize=3.6)
        ax.text(x, ty, lab, ha="center", va="center", fontsize=7, color=c)

    # gap bar
    ax.add_patch(Rectangle((1.9, 4.05), 10.7, 0.45, facecolor="#F3C9C9", edgecolor="#B03A3A",
                           linewidth=0.6))
    ax.text(7.25, 4.28, "10.7 days between biomarker normalisation and cessation (median)",
            ha="center", va="center", fontsize=6.8, color="#8B2020")

    # axis ticks
    for t in range(0, 15, 3):
        ax.plot([t + 0.5, t + 0.5], [5, 4.8], color="#333333", linewidth=0.6)
        ax.text(t + 0.5, 3.3, str(t), ha="center", fontsize=7)
    ax.text(14.6, 3.3, "days", fontsize=7)

    ax.text(0, 9.3, "Timing of biomarker normalisation relative to antimicrobial course",
            fontsize=8, fontweight="bold")
    ax.text(0, 8.0, "94.9% of infants reached CRP <10 mg/L; 82.1% continued antimicrobials for >3 "
                    "further days", fontsize=6.8, color="#555555")
    save(fig, "Figure4_crp_timeline")


if __name__ == "__main__":
    figure1()
    figure2()
    figure3()
    figure4()
    print("\nAll figures written to:", OUT)
    for f in sorted(os.listdir(OUT)):
        print(" ", f, round(os.path.getsize(os.path.join(OUT, f)) / 1024, 1), "KB")
