#!/usr/bin/env python3
"""
Article 59 (P13) — final Publication-Grade Vector PDF Figures (3 Main + 4 Supplementary Figures)
Publication figure updates:
  - Figure_2: Pulls exact 6-decimal R 4.5.3 outputs (OS sHR 2.39; Withdrawal Breakthrough upper CI 11.22)
  - Strict sequential eFigure numbering matching Manuscript first-mention order:
      * eFigure 1 (Figure_S1): OS Concordance (Panel A), Right-Censored KM Completion (Panel B), PMR Withdrawal Lag (Panel C)
      * eFigure 2 (Figure_S2): Transcontinental US FDA, EU EMA, and Japan PMDA Divergence
      * eFigure 3 (Figure_S3): Strict Indication-Linked ESMO-MCBS Clinical Value Audit
      * eFigure 4 (Figure_S4): Twenty-Specification Multiverse Sensitivity Analysis (xlim -2.5 to 74 so Row 18 0.0% square is unclipped!)
All main PDFs: 170.0 mm wide, pdf.fonttype=42 (Type 3 = 0), pure vector.
"""

import json
import shutil
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd

mpl.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "axes.edgecolor": "#333F48",
    "axes.linewidth": 0.75,
    "xtick.color": "#222B33",
    "ytick.color": "#222B33",
    "text.color": "#1E242B",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

BASE = Path(__file__).resolve().parent.parent
RES = BASE / "results"
FIG = BASE / "figures"
PREV = FIG / "previews"
SUB_FIG = FIG / "main"
for d in (FIG, PREV, SUB_FIG):
    d.mkdir(parents=True, exist_ok=True)

W_IN = 170.0 / 25.4  # 6.692913 inches

C_NAVY   = "#00468B"
C_TEAL   = "#009E73"
C_BLUE   = "#0072B2"
C_SKY    = "#56B4E9"
C_ORANGE = "#E69F00"
C_VERM   = "#D55E00"
C_PURP   = "#CC79A7"
C_GRAY   = "#7A8694"
C_DARK   = "#1E242B"

M = json.loads((RES / "master_results.json").read_text(encoding="utf-8"))
df_aa = pd.read_csv(RES / "p13_master_aa_cohort.csv")
df_drg = pd.read_csv(RES / "p13_transcontinental_drugs.csv")
df_esmo = pd.read_csv(RES / "p13_esmo_linked_scorecards.csv")
df_wd = pd.read_csv(RES / "p13_withdrawn_exposure.csv")
df_mv = pd.read_csv(RES / "p13_multiverse_20_specs.csv")


def fmt_p_eq(pv):
    if pv < 0.001:
        return "P < .001"
    if pv < 0.01:
        return f"P = {pv:.3f}".replace("0.", ".")
    return f"P = {pv:.2f}".replace("0.", ".")


def save_dual(fig, name, copy_to_sub=True):
    pdf_p = FIG / f"{name}.pdf"
    png_p = PREV / f"{name}.png"
    fig.savefig(pdf_p, format="pdf")
    fig.savefig(png_p, format="png", dpi=300)
    plt.close(fig)
    if copy_to_sub:
        shutil.copy2(pdf_p, SUB_FIG / f"{name}.pdf")


def wilson_ci(k, n):
    if n == 0:
        return 0.0, 0.0, 0.0
    z = 1.95996
    p = k / n
    den = 1 + z**2 / n
    cen = (p + z**2 / (2 * n)) / den
    rad = z * np.sqrt((p * (1 - p) + z**2 / (4 * n)) / n) / den
    return p * 100, max(0.0, (cen - rad) * 100), min(100.0, (cen + rad) * 100)


# ==============================================================================
# MAIN FIGURE 2: PMR-Verified Day-0 Initiation, Equal Landmarks, Competing Risks
# ==============================================================================
def make_figure_2():
    fig = plt.figure(figsize=(W_IN, 5.45))
    ax1 = fig.add_axes([0.095, 0.56, 0.37, 0.32])
    ax2 = fig.add_axes([0.565, 0.56, 0.41, 0.32])
    ax3 = fig.add_axes([0.365, 0.09, 0.61, 0.34])

    eras = ["Classic (1992–2011)", "Breakthrough (2012–2022)", "Post-FDORA (2023–2026)"]
    era_short = ["Classic\n(1992–2011)", "Breakthrough\n(2012–2022)", "Post-FDORA\n(2023–2026)"]
    fea = M["fdora_era_analysis"]

    uw = fea["underway_by_era"]
    pcts, los, his, ns = [], [], [], []
    for e in eras:
        k = uw[e]["n_underway"]; n = uw[e]["n_linked_ctgov"]
        p, lo, hi = wilson_ci(k, n)
        pcts.append(p); los.append(p - lo); his.append(hi - p); ns.append(f"{k}/{n}")
    x = np.arange(3)
    ax1.bar(x, pcts, width=0.58, color=[C_GRAY, C_BLUE, C_TEAL], edgecolor="#1E242B", lw=0.55)
    ax1.errorbar(x, pcts, yerr=[los, his], fmt="none", ecolor="#1E242B", elinewidth=0.9, capsize=3)
    for i, (p, hi, ntxt) in enumerate(zip(pcts, his, ns)):
        med_m = uw[eras[i]]["median_start_minus_aa_mo"]
        sign_m = f"+{med_m:.1f}" if med_m > 0 else f"−{abs(med_m):.1f}"
        ax1.text(i, p + hi + 2.5, f"{p:.1f}%\n({ntxt})", ha="center", va="bottom", fontsize=6.2, fontweight="bold")
        ax1.text(i, 5.0, f"{sign_m} mo", ha="center", va="bottom", fontsize=6.1, color="white", fontweight="bold")
    ax1.set_xticks(x); ax1.set_xticklabels(era_short, fontsize=6.5)
    ax1.set_ylim(0, 124)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylabel("Underway at Day 0 (%)", fontsize=7.1, fontweight="bold")
    ax1.tick_params(labelsize=6.5)
    uw_p_str = fmt_p_eq(fea["post_vs_pre_fdora_underway_fisher"]["p"])
    ax1.set_title(f"A. Day-0 Underway Compliance ({uw_p_str})", fontsize=7.3, fontweight="bold", loc="left", pad=6)
    ax1.grid(axis="y", color="#E2E8F0", lw=0.5, ls=":"); ax1.set_axisbelow(True)

    lm24 = fea["equal_followup_landmarks"]["24mo"]
    lm36 = fea["equal_followup_landmarks"]["36mo"]
    w = 0.25
    v24_any = [lm24[e]["pct_conv_by_h"] for e in eras]
    v24_os  = [lm24[e]["pct_os_by_h"] for e in eras]
    v36_any = [lm36[e]["pct_conv_by_h"] for e in eras]
    ax2.bar(x - w, v24_any, width=w, color=C_SKY, edgecolor="#1E242B", lw=0.45, label="24-mo Any Conv.")
    ax2.bar(x,     v24_os,  width=w, color=C_TEAL, edgecolor="#1E242B", lw=0.45, label="24-mo OS-Verif.")
    ax2.bar(x + w, v36_any, width=w, color=C_NAVY, edgecolor="#1E242B", lw=0.45, label="36-mo Any Conv.")
    for i in range(3):
        ax2.text(x[i] - w, v24_any[i] + 1.2, f"{v24_any[i]:.1f}%", ha="center", va="bottom", fontsize=6.1)
        ax2.text(x[i],     v24_os[i] + 1.2,  f"{v24_os[i]:.1f}%",  ha="center", va="bottom", fontsize=6.1)
        ax2.text(x[i] + w, v36_any[i] + 1.2, f"{v36_any[i]:.1f}%", ha="center", va="bottom", fontsize=6.1)
    ax2.set_xticks(x)
    ax2.set_xticklabels([f"Classic\n(n={lm24[eras[0]]['n_eligible']})",
                         f"Breakthrough\n(n={lm24[eras[1]]['n_eligible']})",
                         f"Post-FDORA\n(24m n={lm24[eras[2]]['n_eligible']}; 36m n={lm36[eras[2]]['n_eligible']})"], fontsize=6.1)
    ax2.set_ylim(0, 44)
    ax2.set_ylabel("Landmark Conversion (%)", fontsize=7.1, fontweight="bold")
    ax2.tick_params(labelsize=6.5)
    ax2.set_title("B. Equal-Follow-Up 24- & 36-mo Landmarks", fontsize=7.3, fontweight="bold", loc="left", pad=6)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.1)
    ax2.grid(axis="y", color="#E2E8F0", lw=0.5, ls=":"); ax2.set_axisbelow(True)

    rr = M["r_4_5_3_cross_verification"]
    fg_any = rr["fine_gray_any_conversion"]
    fg_os  = rr["fine_gray_os_conversion"]
    cox_wd = rr["cox_clustered_withdrawal"]
    rows_f = [
        ("Any Conv.: Underway vs Post-AA (sHR)", fg_any["underway_at_aa"]["shr"], fg_any["underway_at_aa"]["ci_low"], fg_any["underway_at_aa"]["ci_high"], fg_any["underway_at_aa"]["p"], C_BLUE),
        ("Any Conv.: Solid vs Hematologic (sHR)", fg_any["solid_vs_heme"]["shr"],  fg_any["solid_vs_heme"]["ci_low"],  fg_any["solid_vs_heme"]["ci_high"],  fg_any["solid_vs_heme"]["p"], C_BLUE),
        ("Any Conv.: Single-Arm Pivotal (sHR)",   fg_any["single_arm_pivotal"]["shr"], fg_any["single_arm_pivotal"]["ci_low"], fg_any["single_arm_pivotal"]["ci_high"], fg_any["single_arm_pivotal"]["p"], C_BLUE),
        ("OS Conv.: Underway vs Post-AA (sHR)",   fg_os["underway_at_aa"]["shr"],  fg_os["underway_at_aa"]["ci_low"],  fg_os["underway_at_aa"]["ci_high"],  fg_os["underway_at_aa"]["p"], C_TEAL),
        ("OS Conv.: Solid vs Hematologic (sHR)",  fg_os["solid_vs_heme"]["shr"],   fg_os["solid_vs_heme"]["ci_low"],   fg_os["solid_vs_heme"]["ci_high"],   fg_os["solid_vs_heme"]["p"], C_TEAL),
        ("Withdrawal: Underway vs Post-AA (HR)",  cox_wd["uw"]["hr"],              cox_wd["uw"]["ci_low"],             cox_wd["uw"]["ci_high"],             cox_wd["uw"]["p_robust"], C_VERM),
        ("Withdrawal: Breakthrough vs Classic (HR)", cox_wd["is_bt"]["hr"],        cox_wd["is_bt"]["ci_low"],          cox_wd["is_bt"]["ci_high"],          cox_wd["is_bt"]["p_robust"], C_VERM),
    ]
    yp = np.arange(len(rows_f))[::-1]
    ax3.axvline(1.0, color="#475569", ls="--", lw=0.85)
    for yi, (lbl, est, lo, hi, pv, col) in zip(yp, rows_f):
        ax3.plot([lo, hi], [yi, yi], color=col, lw=1.55)
        ax3.scatter([est], [yi], color=col, s=24, zorder=4, edgecolors="#1E242B", linewidths=0.45)
        p_str = fmt_p_eq(pv)
        ax3.text(17.5, yi, f"{est:.2f} ({lo:.2f}–{hi:.2f}); {p_str}", va="center", ha="left", fontsize=6.2,
                 fontweight="bold" if pv < 0.05 else "normal", color=C_DARK)

    ax3.set_xscale("log")
    ax3.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax3.set_xlim(0.24, 210.0); ax3.set_ylim(-0.7, len(rows_f) + 0.15)
    ax3.set_xticks([0.3, 0.5, 1.0, 2.0, 5.0, 10.0])
    ax3.set_xticklabels(["0.3", "0.5", "1.0", "2.0", "5.0", "10.0"], fontsize=6.5)
    ax3.set_yticks(yp); ax3.set_yticklabels([r[0] for r in rows_f], fontsize=6.3)
    ax3.set_xlabel("Drug-Clustered Fine–Gray sHR / Cause-Specific Cox HR (95% CI, log scale)", fontsize=6.9, fontweight="bold")
    ax3.set_title(f"C. Multivariable Drug-Clustered Models (n = {rr['n_ctgov_linked']} Links; {M['cohort_flow']['n_unique_ncts_evaluable']} Trials)", fontsize=7.1, fontweight="bold", loc="left", pad=8)
    ax3.text(17.5, len(rows_f) - 0.15, "Estimate (95% CI); P", fontsize=6.1, fontweight="bold", color=C_NAVY, va="bottom")
    ax3.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":"); ax3.set_axisbelow(True)

    fig.suptitle("PMR-Verified Day-0 Trial Initiation, Equal-Follow-Up Landmarks, and Competing Risks", fontsize=8.3, fontweight="bold", y=0.965)
    save_dual(fig, "Figure_2", copy_to_sub=True)


# ==============================================================================
# NEW eFigure 1 (Figure_S1): A = OS Concordance, B = Right-Censored KM, C = Withdrawal Lag
# ==============================================================================
def make_efigure_1():
    fig = plt.figure(figsize=(W_IN, 4.35))
    gs = gridspec.GridSpec(1, 3, width_ratios=[0.95, 1.15, 1.0], wspace=0.46, left=0.105, right=0.975, top=0.83, bottom=0.17)

    # Panel A: OS Adjudication Concordance (cited first in Results!)
    ax1 = fig.add_subplot(gs[0, 0])
    da = M["dual_engine_os_adjudication"]
    mat = np.array([[da["tp"], da["fp"]], [da["fn"], da["tn"]]])
    cmap = plt.get_cmap("Blues")
    vmax = max(mat.max(), 1) * 1.18
    for r in range(2):
        for c in range(2):
            v = mat[r, c]
            fc = cmap(v / vmax)
            y_box = 1 - r
            ax1.add_patch(Rectangle((c, y_box), 1.0, 1.0, facecolor=fc, edgecolor="#FFFFFF", linewidth=1.2))
            txt_col = "white" if v > mat.max() * 0.55 else C_DARK
            ax1.text(c + 0.5, y_box + 0.5, f"{v}\n({v/da['n']*100:.1f}%)", ha="center", va="center", fontsize=7.0, fontweight="bold", color=txt_col)
    ax1.set_xlim(0, 2); ax1.set_ylim(0, 2); ax1.set_aspect("equal")
    ax1.set_xticks([0.5, 1.5]); ax1.set_yticks([1.5, 0.5])
    ax1.set_xticklabels(["OS-Verif.", "Surrogate"], fontsize=6.4)
    ax1.set_yticklabels(["OS-Verif.", "Surrogate"], fontsize=6.4)
    ax1.set_xlabel("FDA Indication Adjudication", fontsize=6.8, fontweight="bold")
    ax1.set_ylabel("Automated Check", fontsize=6.9, fontweight="bold")
    ax1.set_title(f"A. OS Concordance (κ = {da['kappa']:.2f})", fontsize=7.2, fontweight="bold", loc="left", pad=6)
    ax1.text(0.5, -0.34, f"Agree: {da['agreement_pct']:.1f}% | AC1 = {da['ac1']:.3f}", transform=ax1.transAxes, ha="center", fontsize=6.2, fontweight="bold", color=C_NAVY)

    # Panel B: Right-Censored KM Completion (cited second in Results!)
    ax2 = fig.add_subplot(gs[0, 1])
    km_df = df_aa[df_aa["pcomp_km_time_yr"].notna() & (df_aa["pcomp_km_time_yr"] != "")].copy()
    t_arr = km_df["pcomp_km_time_yr"].astype(float).values
    e_arr = km_df["pcomp_km_event"].astype(int).values
    uniq = np.sort(np.unique(t_arr[(e_arr == 1) & (t_arr <= 12.0)]))
    S = 1.0; xs = [0.0]; ys = [0.0]
    for u in uniq:
        ar = np.sum(t_arr >= u); d = np.sum((t_arr == u) & (e_arr == 1))
        xs.append(u); ys.append((1 - S) * 100)
        S *= (1.0 - d / ar)
        xs.append(u); ys.append((1 - S) * 100)
    xs.append(12.0); ys.append((1 - S) * 100)
    ax2.step(xs, ys, where="post", color=C_BLUE, lw=1.9)
    km_s = M["fdora_era_analysis"]["confirmatory_completion_km_right_censored"]
    ax2.axhline(50, color="#64748B", ls=":", lw=0.8)
    ax2.axvline(km_s["median_yr"], color=C_VERM, ls="--", lw=1.1)
    ax2.text(11.6, 12.0,
             f"KM med: {km_s['median_yr']:.2f} yr\nACTUAL: {km_s['events']}/{km_s['n']}\nCensored: {km_s['censored']}\n3-yr comp: {km_s['pct_completed_by_3yr']:.1f}%",
             ha="right", va="bottom", fontsize=6.0, fontweight="bold", color=C_DARK,
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#CBD5E1", lw=0.6))
    ax2.set_xlim(0, 12.0); ax2.set_ylim(0, 102)
    ax2.set_xlabel("Years From AA (Right-Censored Dec 2026)", fontsize=6.8, fontweight="bold")
    ax2.set_ylabel("Cumulative Completion (%)", fontsize=7.0, fontweight="bold")
    ax2.tick_params(labelsize=6.5)
    ax2.set_title("B. Right-Censored KM Completion", fontsize=7.2, fontweight="bold", loc="left", pad=6)
    ax2.grid(color="#E2E8F0", lw=0.5, ls=":"); ax2.set_axisbelow(True)

    # Panel C: PMR Readout-to-Withdrawal Lag (cited third in Results!)
    ax3 = fig.add_subplot(gs[0, 2])
    wl = df_wd[df_wd["pcomp_to_event_years"].notna() & (df_wd["pcomp_to_event_years"] != "")].copy()
    wl["lag_mo"] = wl["pcomp_to_event_years"].astype(float) * 12.0
    wl = wl[(wl["lag_mo"] >= 0.0) & (wl["lag_mo"] <= 144.0)]
    pre_l = wl[wl["wd_era"].str.startswith("Pre-FDORA")]["lag_mo"].values
    post_l = wl[wl["wd_era"].str.startswith("Post-FDORA")]["lag_mo"].values
    bp = ax3.boxplot([pre_l, post_l], positions=[0, 1], widths=0.45, patch_artist=True,
                     boxprops=dict(lw=0.8, color="#1E242B"), medianprops=dict(lw=1.5, color="#1E242B"),
                     whiskerprops=dict(lw=0.8, color="#1E242B"), capprops=dict(lw=0.8, color="#1E242B"), showfliers=False)
    bp["boxes"][0].set_facecolor(C_SKY); bp["boxes"][1].set_facecolor(C_ORANGE)
    rng = np.random.default_rng(42)
    ax3.scatter(rng.normal(0, 0.06, len(pre_l)), pre_l, color=C_NAVY, s=18, zorder=4, alpha=0.85)
    ax3.scatter(rng.normal(1, 0.06, len(post_l)), post_l, color=C_VERM, s=18, zorder=4, alpha=0.85)
    wb = M["withdrawal_exposure_burden"]
    ax3.set_xticks([0, 1])
    ax3.set_xticklabels([f"Pre-FDORA\n(n={len(pre_l)}; {wb['readout_to_withdrawal_pre_fdora_median_mo']:.1f}m)",
                         f"Post-FDORA\n(n={len(post_l)}; {wb['readout_to_withdrawal_post_fdora_median_mo']:.1f}m)"], fontsize=6.1)
    ax3.set_ylabel("Readout-to-Withdrawal Lag (Months)", fontsize=7.0, fontweight="bold")
    ax3.tick_params(labelsize=6.5)
    ax3.set_title(f"C. Withdrawal Lag ({fmt_p_eq(wb['readout_to_withdrawal_pre_vs_post_p'])})", fontsize=7.2, fontweight="bold", loc="left", pad=6)
    ax3.grid(axis="y", color="#E2E8F0", lw=0.5, ls=":"); ax3.set_axisbelow(True)

    fig.suptitle("eFigure 1. OS Adjudication Concordance, Right-Censored Completion, and PMR Withdrawal Lag", fontsize=8.1, fontweight="bold", y=0.955)
    save_dual(fig, "Figure_S1", copy_to_sub=False)


# ==============================================================================
# NEW eFigure 2 (Figure_S2): Transcontinental FDA–EMA–PMDA Divergence (old eFigure 1)
# ==============================================================================
def make_efigure_2():
    fig = plt.figure(figsize=(W_IN, 4.85))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.02, 1.10], wspace=0.30, left=0.18, right=0.975, top=0.84, bottom=0.20)

    ax1 = fig.add_subplot(gs[0, 0])
    td = M["transcontinental_divergence"]
    es = td["ema_status_counts"]
    ema_tot = td["n_unique_aa_drugs"]
    p1 = es.get("Authorised (Standard)", 0) / ema_tot * 100
    p2 = es.get("Authorised (CMA)", 0) / ema_tot * 100
    p_pend = td["ema_chmp_opinion_pending_n"] / ema_tot * 100
    p3 = (td["ema_refused_or_app_wd_n"] + td["ema_withdrawn_or_lapsed_n"]) / ema_tot * 100
    p4 = td["ema_not_authorised_n"] / ema_tot * 100

    ax1.barh(2, p1, height=0.52, color=C_TEAL, edgecolor="white", lw=0.6)
    ax1.barh(2, p2, left=p1, height=0.52, color=C_SKY, edgecolor="white", lw=0.6)
    ax1.barh(2, p3 + p_pend, left=p1 + p2, height=0.52, color=C_VERM, edgecolor="white", lw=0.6)
    ax1.barh(2, p4, left=p1 + p2 + p3 + p_pend, height=0.52, color="#CBD5E1", edgecolor="white", lw=0.6)
    ax1.text(p1 / 2, 2, f"Standard\n{p1:.1f}%", ha="center", va="center", fontsize=6.1, fontweight="bold", color="white")
    ax1.text(p1 + p2 / 2, 2, f"CMA\n{p2:.1f}%", ha="center", va="center", fontsize=6.0, fontweight="bold", color="#0B2E47")
    ax1.text(p1 + p2 + p3 + p_pend + p4 / 2, 2, f"None\n{p4:.1f}%", ha="center", va="center", fontsize=6.0, fontweight="bold", color="#334155")
    ax1.text(p1 + p2 + (p3 + p_pend) / 2, 2.33, f"Ref/Wd/Pend {p3 + p_pend:.1f}%", ha="center", va="bottom", fontsize=5.9, color=C_VERM, fontweight="bold")

    jp_app = td["pmda_window_approved_pct"]
    jp_los = td["pmda_window_unapproved_pct"]
    jp_den = td["pmda_window_denom"]
    ax1.barh(1, jp_app, height=0.52, color=C_BLUE, edgecolor="white", lw=0.6)
    ax1.barh(1, jp_los, left=jp_app, height=0.52, color=C_ORANGE, edgecolor="white", lw=0.6)
    ax1.text(jp_app / 2, 1, f"PMDA Approved\n{jp_app:.1f}% ({td['pmda_window_approved_n']}/{jp_den})", ha="center", va="center", fontsize=6.1, fontweight="bold", color="white")
    ax1.text(jp_app + jp_los / 2, 1, f"Unapproved\n{jp_los:.1f}%", ha="center", va="center", fontsize=6.1, fontweight="bold", color="#1E242B")

    n_uniq_wd = df_wd["inn"].str.strip().str.lower().nunique()
    n_eu_drg = df_wd.loc[df_wd["ema_status"].str.startswith("Authorised"), "inn"].str.strip().str.lower().nunique()
    n_jp_drg = df_wd.loc[df_wd["pmda_approved"] == 1, "inn"].str.strip().str.lower().nunique()
    eu_drg_pct = n_eu_drg / n_uniq_wd * 100.0
    jp_drg_pct = n_jp_drg / n_uniq_wd * 100.0

    ax1.barh(0.16, eu_drg_pct, height=0.28, color=C_PURP, edgecolor="white", lw=0.5)
    ax1.barh(-0.16, jp_drg_pct, height=0.28, color=C_VERM, edgecolor="white", lw=0.5)
    ax1.text(eu_drg_pct / 2, 0.16, f"EU Active: {eu_drg_pct:.1f}% ({n_eu_drg}/{n_uniq_wd})", ha="center", va="center", fontsize=6.0, color="white", fontweight="bold")
    ax1.text(jp_drg_pct / 2, -0.16, f"JP Approved: {jp_drg_pct:.1f}% ({n_jp_drg}/{n_uniq_wd})", ha="center", va="center", fontsize=6.0, color="white", fontweight="bold")

    ax1.set_yticks([2, 1, 0])
    ax1.set_yticklabels([f"EU EMA\n(N = {ema_tot} drugs)", f"Japan PMDA\n(2004–Feb 2026;\nn = {jp_den})", f"FDA-Withdrawn*\n(N = {n_uniq_wd} unique\ndrugs)"], fontsize=6.3, fontweight="bold")
    ax1.set_xlim(0, 104); ax1.set_xticks([0, 20, 40, 60, 80, 100])
    ax1.set_xlabel("Proportion of Drug Cohort (%)", fontsize=7.2, fontweight="bold")
    ax1.tick_params(axis="x", labelsize=6.6)
    ax1.set_title("A. Harmonized Drug-Level Disposition", fontsize=7.5, fontweight="bold", loc="left", pad=8)
    ax1.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":"); ax1.set_axisbelow(True)

    ax2 = fig.add_subplot(gs[0, 1])
    drg_pw = df_drg[df_drg["in_pmda_archive_window"] == 1].copy()
    ema_cut = pd.Timestamp("2026-12-09")
    pmda_cut = pd.Timestamp("2026-02-19")
    orig_dt = pd.to_datetime(drg_pw["fda_orig_date"])
    ema_ev = (drg_pw["ema_status"].str.startswith("Authorised") | drg_pw["ema_status"].str.startswith("Withdrawn / Lapsed")) & drg_pw["ema_auth_date"].notna() & (drg_pw["ema_auth_date"] != "")
    pmda_ev = drg_pw["pmda_approved"] == 1
    ema_t = np.where(ema_ev, (pd.to_datetime(drg_pw["ema_auth_date"], errors="coerce") - orig_dt).dt.days / 30.4375, (ema_cut - orig_dt).dt.days / 30.4375)
    pmda_t = np.where(pmda_ev, (pd.to_datetime(drg_pw["pmda_date"], errors="coerce") - orig_dt).dt.days / 30.4375, (pmda_cut - orig_dt).dt.days / 30.4375)
    fda_first = (ema_t > 0) & (pmda_t > 0)

    def km_curve_pos(t_arr, e_arr, max_m=84.0):
        t_arr = np.asarray(t_arr, dtype=float); e_arr = np.asarray(e_arr, dtype=int)
        uniq = np.sort(np.unique(t_arr[(e_arr == 1) & (t_arr <= max_m)]))
        S = 1.0; xs = [0.0]; ys = [0.0]
        for u in uniq:
            ar = np.sum(t_arr >= u); d = np.sum((t_arr == u) & (e_arr == 1))
            xs.append(u); ys.append((1 - S) * 100)
            S *= (1.0 - d / ar)
            xs.append(u); ys.append((1 - S) * 100)
        xs.append(max_m); ys.append((1 - S) * 100)
        return np.array(xs), np.array(ys)

    x_e, y_e = km_curve_pos(ema_t[fda_first], ema_ev[fda_first])
    x_p, y_p = km_curve_pos(pmda_t[fda_first], pmda_ev[fda_first])
    lags = M["r_4_5_3_cross_verification"]["transcontinental_lags"]
    ax2.plot(x_e, y_e, color=C_TEAL, lw=2.0, label=f"EU EMA (signed med {lags['ema_median_mo']:.2f} mo; IQR {lags['ema_iqr'][0]:.2f}–{lags['ema_iqr'][1]:.2f})")
    ax2.plot(x_p, y_p, color=C_ORANGE, lw=2.0, label=f"Japan PMDA (signed med {lags['pmda_median_mo']:.2f} mo; IQR {lags['pmda_iqr'][0]:.2f}–{lags['pmda_iqr'][1]:.2f})")
    ax2.axhline(50, color="#94A3B8", ls=":", lw=0.75)

    p_hl_s = fmt_p_eq(lags["paired_pmda_minus_ema_p"])
    p_cx_s = fmt_p_eq(lags["paired_cox_pmda_vs_ema_p"])
    ax2.text(82.0, 10.0,
             f"Paired PMDA vs EMA (n = {lags['paired_both_n']}):\n"
             f"HL signed diff: +{lags['paired_pmda_minus_ema_hl_mo']:.2f} mo ({p_hl_s})\n"
             f"FDA-first Cox (n = {lags['paired_cox_fda_first_n']}): HR = {lags['paired_cox_pmda_vs_ema_hr']:.2f}\n"
             f"(95% CI {lags['paired_cox_pmda_vs_ema_ci'][0]:.2f}–{lags['paired_cox_pmda_vs_ema_ci'][1]:.2f}; {p_cx_s})",
             ha="right", va="bottom", fontsize=6.1, color=C_DARK,
             bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#CBD5E1", lw=0.65, alpha=0.95))

    ax2.set_xlim(0, 84); ax2.set_ylim(0, 102)
    ax2.set_xticks([0, 12, 24, 36, 48, 60, 72, 84])
    ax2.set_xlabel("Months After Initial US FDA Approval (FDA-First Cohort)", fontsize=7.1, fontweight="bold")
    ax2.set_ylabel("Cumulative Authorization Probability (%)", fontsize=7.2, fontweight="bold")
    ax2.tick_params(labelsize=6.7)
    ax2.set_title("B. Subsequent Authorization (Harmonized Cutoffs)", fontsize=7.4, fontweight="bold", loc="left", pad=8)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.0)
    ax2.grid(color="#E2E8F0", lw=0.5, ls=":"); ax2.set_axisbelow(True)

    fig.suptitle("eFigure 2. Transcontinental US FDA, EU EMA, and Japan PMDA Divergence (Harmonized Cutoffs)", fontsize=8.2, fontweight="bold", y=0.955)
    fig.text(0.50, 0.022,
             "*Drug-level availability among the 29 unique agents accounting for 36 FDA-withdrawn indications\n"
             "(22/36 [61.1%] EU active; 21/36 [58.3%] historical PMDA); includes multi-indication agents authorized for other cancers.",
             ha="center", fontsize=5.9, color="#475569")
    save_dual(fig, "Figure_S2", copy_to_sub=False)


# ==============================================================================
# NEW eFigure 3 (Figure_S3): Strict 1-to-1 Indication-Linked ESMO-MCBS (old eFigure 2)
# ==============================================================================
def make_efigure_3():
    fig = plt.figure(figsize=(W_IN, 4.55))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.12, 1.0], wspace=0.36, left=0.08, right=0.975, top=0.84, bottom=0.18)

    ax1 = fig.add_subplot(gs[0, 0])
    grp_order = [
        ("Converted (OS-Verified)", "OS-Verif.\nAA Conv.", C_TEAL),
        ("Regular Approval Benchmark", "Regular\nBenchmark", C_NAVY),
        ("Converted (Surrogate-Only)", "Surrogate\nAA Conv.", C_SKY),
        ("Ongoing", "Ongoing\nAA", C_ORANGE),
        ("Withdrawn", "Withdrawn\nAA", C_VERM),
    ]
    es_g = M["esmo_mcbs_clinical_value"]["by_pathway_group"]
    x = np.arange(len(grp_order))
    vals, los, his, lbls, cols, ntxts = [], [], [], [], [], []
    for k, short, col in grp_order:
        rec = es_g[k]
        p, lo, hi = wilson_ci(rec["n_scb"], rec["n"])
        vals.append(p); los.append(p - lo); his.append(hi - p)
        lbls.append(short); cols.append(col); ntxts.append(f"{rec['n_scb']}/{rec['n']}")

    ax1.bar(x, vals, width=0.58, color=cols, edgecolor="#1E242B", lw=0.5)
    ax1.errorbar(x, vals, yerr=[los, his], fmt="none", ecolor="#1E242B", elinewidth=0.9, capsize=2.8)
    ax1.axhline(es_g["Regular Approval Benchmark"]["scb_pct"], color=C_NAVY, ls="--", lw=0.8, alpha=0.65)
    for i, (p, hi, nt) in enumerate(zip(vals, his, ntxts)):
        ax1.text(i, min(91.0, p + hi + 2.5), f"{p:.1f}%\n({nt})", ha="center", va="bottom", fontsize=6.2, fontweight="bold")

    ax1.set_xticks(x); ax1.set_xticklabels(lbls, fontsize=6.3)
    ax1.set_ylim(0, 102)
    ax1.set_ylabel("ESMO-MCBS Substantial Benefit (%)", fontsize=7.3, fontweight="bold")
    ax1.tick_params(axis="y", labelsize=6.7)
    ax1.set_title(f"A. Strict 1-to-1 Linked Scorecards (N = {M['esmo_mcbs_clinical_value']['total_fda_scorable_included']})", fontsize=7.5, fontweight="bold", loc="left", pad=8)
    ax1.grid(axis="y", color="#E2E8F0", lw=0.5, ls=":"); ax1.set_axisbelow(True)

    ax2 = fig.add_subplot(gs[0, 1])
    glm_st = M["r_4_5_3_cross_verification"]["esmo_mcbs_summary"]["glm_by_state_clustered"]
    glm_bi = M["r_4_5_3_cross_verification"]["esmo_mcbs_summary"]["glm_aa_vs_reg_clustered"]
    glm_so = M["r_4_5_3_cross_verification"]["esmo_mcbs_summary"]["glm_solid_only_clustered"]
    f_items = [
        ("OS-Verified AA Conv.\nvs Regular", glm_st["grp_fConverted (OS-Verified)"]["or"], glm_st["grp_fConverted (OS-Verified)"]["ci_low"], glm_st["grp_fConverted (OS-Verified)"]["ci_high"], glm_st["grp_fConverted (OS-Verified)"]["p_cluster"], C_TEAL),
        ("Surrogate-Only AA Conv.\nvs Regular", glm_st["grp_fConverted (Surrogate-Only)"]["or"], glm_st["grp_fConverted (Surrogate-Only)"]["ci_low"], glm_st["grp_fConverted (Surrogate-Only)"]["ci_high"], glm_st["grp_fConverted (Surrogate-Only)"]["p_cluster"], C_SKY),
        ("All AA vs Regular\n(Adjusted for Form 3)", glm_bi["is_aa_num"]["or"], glm_bi["is_aa_num"]["ci_low"], glm_bi["is_aa_num"]["ci_high"], glm_bi["is_aa_num"]["p_cluster"], C_BLUE),
        ("Hematology (MCBS:H)\nvs Solid (v2.0)", glm_bi["is_heme"]["or"], glm_bi["is_heme"]["ci_low"], glm_bi["is_heme"]["ci_high"], glm_bi["is_heme"]["p_cluster"], C_GRAY),
        ("Single-Arm Form 3\nvs Randomized (All)", glm_bi["is_sa"]["or"], glm_bi["is_sa"]["ci_low"], glm_bi["is_sa"]["ci_high"], glm_bi["is_sa"]["p_cluster"], C_VERM),
        ("Single-Arm Form 3\nvs Randomized (Solid)", glm_so["is_sa"]["or"], glm_so["is_sa"]["ci_low"], glm_so["is_sa"]["ci_high"], glm_so["is_sa"]["p_cluster"], C_PURP),
    ]
    yp = np.arange(len(f_items))[::-1]
    ax2.axvline(1.0, color="#475569", ls="--", lw=0.85)
    for yi, (lbl, est, lo, hi, pv, col) in zip(yp, f_items):
        ax2.plot([lo, hi], [yi, yi], color=col, lw=1.65)
        ax2.scatter([est], [yi], color=col, s=25, zorder=4, edgecolors="#1E242B", linewidths=0.45)
        p_s = fmt_p_eq(pv)
        ax2.text(12.0, yi, f"{est:.2f} ({lo:.2f}–{hi:.2f})\n{p_s}", va="center", ha="left", fontsize=6.1,
                 fontweight="bold" if pv < 0.05 else "normal", color=C_DARK)

    ax2.set_xscale("log")
    ax2.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax2.set_xlim(0.008, 220.0)
    ax2.set_xticks([0.01, 0.05, 0.2, 1.0, 5.0, 10.0])
    ax2.set_xticklabels(["0.01", "0.05", "0.2", "1.0", "5.0", "10"], fontsize=6.5)
    ax2.set_yticks(yp); ax2.set_yticklabels([r[0] for r in f_items], fontsize=6.2)
    ax2.set_xlabel("Drug-Clustered Odds Ratio for SCB (95% CI)", fontsize=7.1, fontweight="bold")
    ax2.set_title("B. Drug-Clustered Predictors of SCB", fontsize=7.5, fontweight="bold", loc="left", pad=8)
    ax2.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":"); ax2.set_axisbelow(True)

    f_ong = M["r_4_5_3_cross_verification"]["esmo_mcbs_summary"]["fisher_by_state"]["Ongoing"]
    f_wd = M["r_4_5_3_cross_verification"]["esmo_mcbs_summary"]["fisher_by_state"]["Withdrawn"]
    fig.suptitle("eFigure 3. Strict Indication-Linked ESMO-MCBS Clinical Value Audit (Zero Circular Fallbacks)", fontsize=8.1, fontweight="bold", y=0.955)
    n_excl_esmo = M["esmo_mcbs_clinical_value"]["excluded_unmatched_or_superseded_aa_scorecards"]
    fig.text(0.50, 0.022,
             f"{n_excl_esmo} unmatched/superseded AA scorecards excluded from primary comparison. Ongoing AA (0/{f_ong['n']}, 0.0%; Fisher P < .001 vs Regular) and\n"
             f"Withdrawn AA (0/{f_wd['n']}, 0.0%; Fisher {fmt_p_eq(f_wd['p'])}) omitted from logistic forest owing to complete separation.",
             ha="center", fontsize=6.0, color="#475569")
    save_dual(fig, "Figure_S3", copy_to_sub=False)


# ==============================================================================
# NEW eFigure 4 (Figure_S4): 20-Specification Multiverse Audit (old eFigure 3; P2-4 xlim -2.5!)
# ==============================================================================
def make_efigure_4():
    fig = plt.figure(figsize=(W_IN, 6.2))
    ax = fig.add_axes([0.45, 0.095, 0.405, 0.80])

    mv = df_mv.iloc[::-1].reset_index(drop=True)
    yp = np.arange(len(mv))
    p_ref = df_mv.iloc[0]
    ax.axvline(p_ref["cif5_any_conv_pct"], color=C_NAVY, ls=":", lw=0.8, alpha=0.6)
    ax.axvline(p_ref["cif5_os_conv_pct"],  color=C_TEAL, ls=":", lw=0.8, alpha=0.6)
    ax.axvline(p_ref["cif5_withdrawn_pct"], color=C_VERM, ls=":", lw=0.8, alpha=0.6)

    for i, r in mv.iterrows():
        if pd.notna(r["cif5_any_conv_pct"]):
            ax.plot([r["cif5_withdrawn_pct"], r["cif5_any_conv_pct"]], [i, i], color="#CBD5E1", lw=0.8, zorder=1)
            ax.scatter([r["cif5_any_conv_pct"]], [i], color=C_NAVY, marker="o", s=26, zorder=4, label="5-yr Any Conv." if i == len(mv) - 1 else "")
            ax.scatter([r["cif5_os_conv_pct"]],  [i], color=C_TEAL, marker="D", s=22, zorder=4, label="5-yr OS-Verif." if i == len(mv) - 1 else "")
            ax.scatter([r["cif5_withdrawn_pct"]], [i], color=C_VERM, marker="s", s=22, zorder=4, label="5-yr Withdrawn" if i == len(mv) - 1 else "")
        else:
            ax.text(36, i, f"Not estimable at 5 yr (max FU {r['max_fu_yr']:.2f} yr)", va="center", ha="center", fontsize=6.0, style="italic", color=C_GRAY)

    ax.set_yticks(yp)
    clean_specs = [str(r["spec"]).replace("(PMR + Blind Verified)", "(PMR-Verified)") for _, r in mv.iterrows()]
    ax.set_yticklabels([f"{lbl} (n={int(r['n'])})" for lbl, (_, r) in zip(clean_specs, mv.iterrows())], fontsize=6.0)
    ax.set_xlim(-2.5, 74)
    ax.set_xticks([0, 10, 20, 30, 40, 50, 60, 70])
    ax.set_xlabel("5-Year Aalen–Johansen Cumulative Incidence (%)", fontsize=7.4, fontweight="bold")
    ax.tick_params(axis="x", labelsize=6.7)
    ax.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":"); ax.set_axisbelow(True)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.07), ncol=3, frameon=False, fontsize=6.3, handletextpad=0.3, columnspacing=0.8)

    ax_r = fig.add_axes([0.865, 0.095, 0.125, 0.80], sharey=ax)
    ax_r.axis("off"); ax_r.set_xlim(0, 1)
    ax_r.text(0.0, len(mv) - 0.1, "OS/Conv", fontsize=6.2, fontweight="bold", color=C_TEAL)
    for i, r in mv.iterrows():
        ax_r.text(0.0, i, f"{r['os_share_of_conv_pct']:4.1f}%", va="center", fontsize=6.0, family="monospace", color=C_DARK)

    fig.suptitle("eFigure 4. Twenty-Specification Multiverse Sensitivity Analysis Across Cohorts & Strata", fontsize=8.4, fontweight="bold", y=0.97)
    save_dual(fig, "Figure_S4", copy_to_sub=False)


if __name__ == "__main__":
    make_figure_2()
    make_efigure_1()
    make_efigure_2()
    make_efigure_3()
    make_efigure_4()
    print("final rebuilt Figure_2 + reordered eFigures 1-4 successfully.")
