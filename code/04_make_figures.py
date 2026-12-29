#!/usr/bin/env python3
"""
FDA Oncology Accelerated Approvals (1992–2026) — final Publication-Grade Vector PDF Figures (JAMA Oncology 3 Main + 4 Supp)
Reproducible Figure Specifications:
  - Figure_1: Refreshed from final cleaned cohort (Danyelza/Keytruda/Biomarker fixes)
  - Figure_2: Panel A displays unbiased baseline ascertainable cohort (n = 202; 42/42 [100.0%] >=1 PMR;
              40/42 [95.2%] all efficacy PMRs); Panel C promotes primary unbiased n = 202 analytic
              drug-clustered Fine-Gray & Cause-Specific Cox models (showing null Withdrawal sHR 0.69 &
              Cox HR 2.15, plus cleaned Biomarker OS sHR 0.32 & Solid OS sHR 4.30)
  - Figure_3: Upgraded right column displays verified Dec 2026 EMA indication-level 3-state status
              (EU= same-indication active [8], EU† different-indication only [14], – none [14]) alongside
              molecule-level Japan PMDA (JP* [21]); legend explicitly distinguishes Withdrawal Period
  - eFigure 1 (Figure_S1): Updated KM completion median (3.40 yr; 95% CI, 2.93-4.65)
  - eFigure 2 (Figure_S2): Panel A shows verified Dec 2026 EMA indication-level breakdown for withdrawn
              indications; Panel B promotes common Feb 19, 2026 cutoff across all n = 114 / n = 102 FDA-first
  - eFigure 3 (Figure_S3): Panel A adds exact Clopper-Pearson 95% CIs + Form 3 % tags; Panel B separates
              Form-3-adjusted lifecycle model (n = 517) from Non-Form-3 randomized subset (n = 416) with ZERO mixing
  - eFigure 4 (Figure_S4): Refreshed 20-specification multiverse with cleaned biomarker strata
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


def fmt_p_jama_eq(pv):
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


def clopper_pearson_ci(k, n):
    if n == 0:
        return 0.0, 0.0, 0.0
    from scipy.stats import beta as beta_dist
    p = k / n
    lo = 0.0 if k == 0 else float(beta_dist.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(0.975, k + 1, n - k))
    return p * 100.0, lo * 100.0, hi * 100.0


def compute_aj_step_curve(fu_arr, st_arr, max_t=12.0):
    t = np.asarray(fu_arr, dtype=float)
    s = np.asarray(st_arr, dtype=int)
    uniq = np.sort(np.unique(t[(s > 0) & (t <= max_t)]))
    S = 1.0
    c1 = c2 = c3 = 0.0
    xs = [0.0]; y1 = [0.0]; y2 = [0.0]; y3 = [0.0]
    for u in uniq:
        at_risk = np.sum(t >= u)
        if at_risk == 0:
            break
        d1 = np.sum((t == u) & (s == 1))
        d2 = np.sum((t == u) & (s == 2))
        d3 = np.sum((t == u) & (s == 3))
        dtot = d1 + d2 + d3
        xs.append(u); y1.append(c1 * 100); y2.append(c2 * 100); y3.append(c3 * 100)
        c1 += S * (d1 / at_risk)
        c2 += S * (d2 / at_risk)
        c3 += S * (d3 / at_risk)
        S *= (1.0 - dtot / at_risk)
        xs.append(u); y1.append(c1 * 100); y2.append(c2 * 100); y3.append(c3 * 100)
    xs.append(max_t); y1.append(c1 * 100); y2.append(c2 * 100); y3.append(c3 * 100)
    return np.array(xs), np.array(y1), np.array(y2), np.array(y3)


# ==============================================================================
# MAIN FIGURE 1: 34-Year Four-State Competing-Risks Lifecycle & Modality Outcomes
# ==============================================================================
def make_figure_1():
    fig = plt.figure(figsize=(W_IN, 4.95))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.15, 1.0], wspace=0.48, left=0.085, right=0.975, top=0.86, bottom=0.185)

    ax1 = fig.add_subplot(gs[0, 0])
    xs, y_os, y_surr, y_wd = compute_aj_step_curve(df_aa["fu_years"], df_aa["cr_state"], max_t=12.0)
    y_c1 = y_os
    y_c2 = y_os + y_surr
    y_c3 = y_os + y_surr + y_wd
    y_top = np.full_like(xs, 100.0)

    ax1.fill_between(xs, 0, y_c1, color=C_TEAL, alpha=0.88, label="Converted (OS-Verified)")
    ax1.fill_between(xs, y_c1, y_c2, color=C_SKY, alpha=0.88, label="Converted (Surrogate-Only)")
    ax1.fill_between(xs, y_c2, y_c3, color=C_VERM, alpha=0.88, label="Withdrawn")
    ax1.fill_between(xs, y_c3, y_top, color="#E9EEF3", alpha=0.95, label="Ongoing / Unverified")
    ax1.plot(xs, y_c1, color="#00664B", lw=0.9)
    ax1.plot(xs, y_c2, color="#1F6D99", lw=0.9)
    ax1.plot(xs, y_c3, color="#9E3D00", lw=0.9)
    for xv in (3, 5, 10):
        ax1.axvline(xv, color="#4A5568", ls="--", lw=0.7, alpha=0.75)

    c5 = M["competing_risks_cif_python"]["overall"]["5yr"]
    c10 = M["competing_risks_cif_python"]["overall"]["10yr"]
    ax1.text(5.15, c5["os_conv"] * 0.48, f"5 yr: {c5['os_conv']:.1f}%", fontsize=6.5, fontweight="bold", color="white")
    ax1.text(5.15, c5["os_conv"] + c5["surr_conv"] * 0.50, f"5 yr: {c5['surr_conv']:.1f}%", fontsize=6.5, fontweight="bold", color="#0B2E47")
    ax1.text(10.15, c10["os_conv"] * 0.48, f"10 yr:\n{c10['os_conv']:.1f}%", fontsize=6.3, fontweight="bold", color="white", va="center")
    ax1.text(10.15, c10["os_conv"] + c10["surr_conv"] * 0.50, f"10 yr:\n{c10['surr_conv']:.1f}%", fontsize=6.3, fontweight="bold", color="#0B2E47", va="center")
    ax1.text(10.15, c10["any_conv"] + c10["withdrawn"] * 0.52, f"10 yr:\n{c10['withdrawn']:.1f}%", fontsize=6.3, fontweight="bold", color="white", va="center")
    ax1.text(0.30, 81.5, f"At 5 yr:\nOngoing: {c5['ongoing']:.1f}%\nWithdrawn: {c5['withdrawn']:.1f}%", fontsize=6.2, fontweight="bold", color="#334155",
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CBD5E1", lw=0.6, alpha=0.94))

    ax1.set_xlim(0, 12.0); ax1.set_ylim(0, 100)
    ax1.set_xticks([0, 2, 3, 5, 8, 10, 12])
    ax1.set_xlabel("Years Since FDA Accelerated Approval", fontsize=7.6, fontweight="bold")
    ax1.set_ylabel("State Probability (%)", fontsize=7.6, fontweight="bold")
    ax1.tick_params(labelsize=6.9)
    ax1.set_title(f"A. 4-State Aalen–Johansen Trajectory (N = {M['lifecycle_counts']['total']})", fontsize=7.8, fontweight="bold", loc="left", pad=8)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.175), ncol=2, frameon=False, fontsize=6.4, handlelength=1.2, columnspacing=1.0)

    ax2 = fig.add_subplot(gs[0, 1])
    mod_map = M["lifecycle_counts"]["by_modality"]
    mods = sorted(mod_map.keys(), key=lambda k: mod_map[k]["total"])
    short_lbl = {
        "Targeted Small Molecule": "Targeted TKI/SM",
        "Immune Checkpoint Inhibitor": "Checkpoint Inhibitor",
        "Cytotoxic/Hormonal": "Cytotoxic / Hormonal",
        "Monoclonal Antibody/Biologic": "Monoclonal Ab",
        "Bispecific Antibody": "Bispecific Ab",
        "Antibody-Drug Conjugate": "ADC",
        "Cell/Gene Therapy": "Cell / Gene (CBER)",
    }
    y_pos = np.arange(len(mods))
    v_os   = np.array([mod_map[m]["converted_os"] for m in mods])
    v_surr = np.array([mod_map[m]["converted_surrogate"] for m in mods])
    v_wd   = np.array([mod_map[m]["withdrawn"] for m in mods])
    v_ong  = np.array([mod_map[m]["ongoing"] for m in mods])
    v_tot  = v_os + v_surr + v_wd + v_ong

    h = 0.62
    ax2.barh(y_pos, v_os, height=h, color=C_TEAL)
    ax2.barh(y_pos, v_surr, left=v_os, height=h, color=C_SKY)
    ax2.barh(y_pos, v_wd, left=v_os + v_surr, height=h, color=C_VERM)
    ax2.barh(y_pos, v_ong, left=v_os + v_surr + v_wd, height=h, color="#CBD5E1", edgecolor="#94A3B8", lw=0.4)
    for i, tot in enumerate(v_tot):
        ax2.text(tot + 1.5, i, f"n={tot} ({v_os[i]} OS, {v_wd[i]} Wd)", va="center", ha="left", fontsize=6.3, color=C_DARK)

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([short_lbl.get(m, m) for m in mods], fontsize=6.5)
    ax2.set_xlim(0, 154); ax2.set_xticks([0, 30, 60, 90, 120])
    ax2.set_xlabel("Unique FDA Oncology AA Indications (n)", fontsize=7.5, fontweight="bold")
    ax2.tick_params(labelsize=6.8)
    ax2.set_title("B. Outcomes by Therapeutic Modality", fontsize=7.8, fontweight="bold", loc="left", pad=8)
    ax2.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":"); ax2.set_axisbelow(True)

    fig.suptitle("Thirty-Four-Year US FDA Oncology Accelerated Approval Competing-Risks Lifecycle (1992–2026)", fontsize=8.8, fontweight="bold", y=0.96)
    save_dual(fig, "Figure_1", copy_to_sub=True)


# ==============================================================================
# MAIN FIGURE 2: PMR-Verified Day-0 Initiation (n = 202), Landmarks, Analytic CR Models
# ==============================================================================
def make_figure_2():
    fig = plt.figure(figsize=(W_IN, 5.75))
    ax1 = fig.add_axes([0.095, 0.575, 0.37, 0.305])
    ax2 = fig.add_axes([0.565, 0.575, 0.41, 0.305])
    ax3 = fig.add_axes([0.390, 0.085, 0.585, 0.365])

    eras = ["Classic (1992–2011)", "Breakthrough (2012–2022)", "Post-FDORA (2023–2026)"]
    era_short = ["Classic\n(1992–2011)", "Breakthrough\n(2012–2022)", "Post-FDORA\n(2023–2026)"]
    fea = M["fdora_era_analysis"]
    rr = M["r_4_5_3_cross_verification"]
    d202 = rr["day0_ascertainable_202"]

    # Panel A: Primary unbiased baseline ascertainable cohort (n = 202; includes 2 Day-0 nonstarters in Breakthrough!)
    a202_df = df_aa[df_aa["ct_link_source"] != "Unlinked_PreCTgov"].copy()
    a202_df["uw202"] = a202_df["underway_at_aa"].fillna(0).astype(int)
    uw = fea["underway_by_era"]
    pcts, los, his, ns = [], [], [], []
    for e in eras:
        sub_e = a202_df[a202_df["era"] == e]
        k = int((sub_e["uw202"] == 1).sum()); n = int(len(sub_e))
        p, lo, hi = clopper_pearson_ci(k, n)
        pcts.append(p); los.append(p - lo); his.append(hi - p); ns.append(f"{k}/{n}")
    x = np.arange(3)
    ax1.bar(x, pcts, width=0.58, color=[C_GRAY, C_BLUE, C_TEAL], edgecolor="#1E242B", lw=0.55)
    ax1.errorbar(x, pcts, yerr=[los, his], fmt="none", ecolor="#1E242B", elinewidth=0.9, capsize=3)
    for i, (p, hi, ntxt) in enumerate(zip(pcts, his, ns)):
        med_m = uw[eras[i]]["median_start_minus_aa_mo"]
        sign_m = f"+{med_m:.1f}" if med_m > 0 else f"−{abs(med_m):.1f}"
        ax1.text(i, p + hi + 2.2, f"{p:.1f}%\n({ntxt})", ha="center", va="bottom", fontsize=6.1, fontweight="bold")
        ax1.text(i, 5.0, f"{sign_m} mo", ha="center", va="bottom", fontsize=6.0, color="white", fontweight="bold")
    ax1.text(2.0, 44.0, "All eff. PMRs:\n40/42 (95.2%)", ha="center", va="center", fontsize=5.55, color="#0B2E47",
             fontweight="bold", bbox=dict(boxstyle="round,pad=0.20", fc="white", ec=C_TEAL, lw=0.6, alpha=0.93))
    ax1.set_xticks(x); ax1.set_xticklabels(era_short, fontsize=6.4)
    ax1.set_ylim(0, 126)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylabel("Underway at Day 0 (%)", fontsize=7.0, fontweight="bold")
    ax1.tick_params(labelsize=6.4)
    uw_p_str = fmt_p_jama_eq(d202["fisher_p"])
    ax1.set_title(f"A. Day-0 Initiation (n = {d202['n']}; {uw_p_str})", fontsize=6.9, fontweight="bold", loc="left", pad=6)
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
        ax2.text(x[i] - w, v24_any[i] + 1.1, f"{v24_any[i]:.1f}%", ha="center", va="bottom", fontsize=6.0)
        ax2.text(x[i],     v24_os[i] + 1.1,  f"{v24_os[i]:.1f}%",  ha="center", va="bottom", fontsize=6.0)
        ax2.text(x[i] + w, v36_any[i] + 1.1, f"{v36_any[i]:.1f}%", ha="center", va="bottom", fontsize=6.0)
    ax2.set_xticks(x)
    ax2.set_xticklabels([f"Classic\n(n={lm24[eras[0]]['n_eligible']})",
                         f"Breakthrough\n(n={lm24[eras[1]]['n_eligible']})",
                         f"Post-FDORA\n(24m n={lm24[eras[2]]['n_eligible']}; 36m n={lm36[eras[2]]['n_eligible']})"], fontsize=6.0)
    ax2.set_ylim(0, 44)
    ax2.set_ylabel("Landmark Conversion (%)", fontsize=7.0, fontweight="bold")
    ax2.tick_params(labelsize=6.4)
    ax2.set_title("B. Equal-Follow-Up 24- & 36-mo Landmarks", fontsize=7.1, fontweight="bold", loc="left", pad=6)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=5.9)
    ax2.grid(axis="y", color="#E2E8F0", lw=0.5, ls=":"); ax2.set_axisbelow(True)

    # Panel C: PRIMARY UNBIASED n = 202 Analytic Clustered Fine-Gray & Cause-Specific Cox
    fg_any = rr["fine_gray_202_any_conversion"]
    fg_os  = rr["fine_gray_202_os_conversion"]
    fg_wd  = rr["fine_gray_202_withdrawal"]
    cox_wd = rr["cox_202_withdrawal"]
    rows_f = [
        ("Any Conv.: Underway vs Not (FG sHR)",    fg_any["underway_at_aa"]["shr"], fg_any["underway_at_aa"]["ci_low"], fg_any["underway_at_aa"]["ci_high"], fg_any["underway_at_aa"]["p"], C_BLUE),
        ("Any Conv.: Solid vs Heme (FG sHR)",      fg_any["solid_vs_heme"]["shr"],  fg_any["solid_vs_heme"]["ci_low"],  fg_any["solid_vs_heme"]["ci_high"],  fg_any["solid_vs_heme"]["p"], C_BLUE),
        ("OS Conv.: Underway vs Not (FG sHR)",     fg_os["underway_at_aa"]["shr"],  fg_os["underway_at_aa"]["ci_low"],  fg_os["underway_at_aa"]["ci_high"],  fg_os["underway_at_aa"]["p"], C_TEAL),
        ("OS Conv.: Solid vs Heme (FG sHR)",       fg_os["solid_vs_heme"]["shr"],   fg_os["solid_vs_heme"]["ci_low"],   fg_os["solid_vs_heme"]["ci_high"],   fg_os["solid_vs_heme"]["p"], C_TEAL),
        ("OS Conv.: Biomarker-Selected (FG sHR)",  fg_os["biomarker_selected"]["shr"], fg_os["biomarker_selected"]["ci_low"], fg_os["biomarker_selected"]["ci_high"], fg_os["biomarker_selected"]["p"], C_TEAL),
        ("Withdrawal: Underway vs Not (FG sHR)",   fg_wd["underway_at_aa"]["shr"],  fg_wd["underway_at_aa"]["ci_low"],  fg_wd["underway_at_aa"]["ci_high"],  fg_wd["underway_at_aa"]["p"], C_VERM),
        ("Withdrawal: Underway vs Not (Cox HR)",   cox_wd["uw"]["hr"],              cox_wd["uw"]["ci_low"],             cox_wd["uw"]["ci_high"],             cox_wd["uw"]["p_robust"], C_ORANGE),
        ("Withdrawal: Breakthrough vs Classic (HR)", cox_wd["is_bt"]["hr"],         cox_wd["is_bt"]["ci_low"],          cox_wd["is_bt"]["ci_high"],          cox_wd["is_bt"]["p_robust"], C_ORANGE),
    ]
    yp = np.arange(len(rows_f))[::-1]
    ax3.axvline(1.0, color="#475569", ls="--", lw=0.85)
    for yi, (lbl, est, lo, hi, pv, col) in zip(yp, rows_f):
        ax3.plot([lo, hi], [yi, yi], color=col, lw=1.55)
        ax3.scatter([est], [yi], color=col, s=23, zorder=4, edgecolors="#1E242B", linewidths=0.45)
        p_str = fmt_p_jama_eq(pv)
        ax3.text(14.0, yi, f"{est:.2f} ({lo:.2f}–{hi:.2f}); {p_str}", va="center", ha="left", fontsize=6.0,
                 fontweight="bold" if pv < 0.05 else "normal", color=C_DARK)

    ax3.set_xscale("log")
    ax3.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax3.set_xlim(0.13, 210.0); ax3.set_ylim(-0.65, len(rows_f) + 0.15)
    ax3.set_xticks([0.2, 0.5, 1.0, 2.0, 5.0, 10.0])
    ax3.set_xticklabels(["0.2", "0.5", "1.0", "2.0", "5.0", "10.0"], fontsize=6.4)
    ax3.set_yticks(yp); ax3.set_yticklabels([r[0] for r in rows_f], fontsize=6.1)
    ax3.set_xlabel("Analytic Drug-Clustered Fine–Gray sHR / Cause-Specific Cox HR (95% CI, log scale)", fontsize=6.7, fontweight="bold")
    ax3.set_title(f"C. Multivariable Drug-Clustered Models (Baseline Cohort, n = {d202['n']})", fontsize=7.0, fontweight="bold", loc="left", pad=8)
    ax3.text(14.0, len(rows_f) - 0.15, "Estimate (95% CI); P", fontsize=6.0, fontweight="bold", color=C_NAVY, va="bottom")
    ax3.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":"); ax3.set_axisbelow(True)

    fig.suptitle("PMR-Verified Day-0 Trial Initiation, Equal-Follow-Up Landmarks, and Competing Risks", fontsize=8.3, fontweight="bold", y=0.968)
    save_dual(fig, "Figure_2", copy_to_sub=True)


# ==============================================================================
# MAIN FIGURE 3: Pre-Withdrawal Market Exposure Swimmer Plot (All 36 Withdrawn AAs)
# ==============================================================================
def make_figure_3():
    fig = plt.figure(figsize=(W_IN, 7.20))
    ax = fig.add_axes([0.300, 0.080, 0.475, 0.785])

    wd_s = df_wd.sort_values("fu_years", ascending=True).reset_index(drop=True)
    y_pos = np.arange(len(wd_s))
    colors = [C_VERM if str(e).startswith("Post-FDORA") else C_BLUE for e in wd_s["wd_era"]]

    ax.barh(y_pos, wd_s["fu_years"], height=0.70, color=colors, edgecolor="#1E242B", lw=0.35, alpha=0.92)
    wb = M["withdrawal_exposure_burden"]
    med_all = wb["median_exposure_years"]
    ax.axvline(med_all, color="#1E242B", ls="--", lw=0.95)
    ax.text(med_all + 0.18, 4.9, f"Overall median:\n{med_all:.2f} yr", fontsize=6.2, fontweight="bold", color=C_DARK,
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#94A3B8", lw=0.6))

    ylabels = []
    for _, r in wd_s.iterrows():
        br = str(r["brand"]).title().capitalize() if str(r["brand"]).isupper() else str(r["brand"]).title()
        ts = (str(r["tumor_detail"])
              .replace("Leukemia/MPN", "Leukemia")
              .replace("Myeloma/Amyloidosis", "Myeloma")
              .replace("Biliary/CCA", "CCA")
              .replace("Gastroesophageal", "Gastric")
              .replace("Gynecologic", "Ovarian")
              .replace("Follicular Lymphoma (FL)", "FL")
              .replace("Marginal Zone Lymphoma (MZL)", "MZL")
              .replace("Mantle Cell Lymphoma (MCL)", "MCL")
              .replace("Urothelial (1L Cis-Ineligible)", "UC (1L)")
              .replace("Urothelial (2L Platinum-Refractory)", "UC (2L)"))
        ylabels.append(f"{br} — {ts} ({str(r['aa_date'])[:4]}–{str(r['event_date'])[:4]})")

    ax.set_yticks(y_pos); ax.set_yticklabels(ylabels, fontsize=6.1)
    ax.set_xlim(0, 12.6); ax.set_ylim(-0.7, len(wd_s) - 0.2)
    ax.set_xlabel("Unverified US Market-Exposure Duration Before Withdrawal (Years)", fontsize=7.4, fontweight="bold")
    ax.tick_params(axis="x", labelsize=6.8)
    ax.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":"); ax.set_axisbelow(True)

    ax_r = fig.add_axes([0.785, 0.080, 0.210, 0.785], sharey=ax)
    ax_r.axis("off"); ax_r.set_xlim(0, 1)
    ax_r.text(0.01, len(wd_s) - 0.05, "Yr   | EU(Ind)/JP*", fontsize=5.95, fontweight="bold", color=C_NAVY, va="bottom")
    for i, r in wd_s.iterrows():
        yr_v = float(r["fu_years"])
        ema_ind = str(r.get("ema_indication_status_dec2026", ""))
        if ema_ind.startswith("Same-indication"):
            eu_b = "EU="
            col_t = "#B91C1C"
            fw = "bold"
        elif ema_ind.startswith("Different indication"):
            eu_b = "EU†"
            col_t = C_NAVY
            fw = "normal"
        else:
            eu_b = " – "
            col_t = C_DARK if int(r["pmda_approved"]) == 1 else C_GRAY
            fw = "normal"
        jp_b = "JP*" if int(r["pmda_approved"]) == 1 else "–"
        ax_r.text(0.01, i, f"{yr_v:4.1f} | {eu_b}/{jp_b}", va="center", ha="left", fontsize=5.9,
                  family="monospace", color=col_t, fontweight=fw)

    handles = [
        Patch(facecolor=C_BLUE, edgecolor="#1E242B", lw=0.4, label=f"Pre-FDORA Withdrawal Period (1992–2022; n={wb['pre_fdora_wd_n']}; med {wb['pre_fdora_wd_median_yr']:.2f} yr)"),
        Patch(facecolor=C_VERM, edgecolor="#1E242B", lw=0.4, label=f"Post-FDORA Withdrawal Period (2023–2026; n={wb['post_fdora_wd_n']}; med {wb['post_fdora_wd_median_yr']:.2f} yr)"),
    ]
    ax.legend(handles=handles, loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=5.75)

    n_uniq_wd = df_wd["inn"].str.strip().str.lower().nunique()
    n_jp_drg = df_wd.loc[df_wd["pmda_approved"] == 1, "inn"].str.strip().str.lower().nunique()
    fig.suptitle(f"Pre-Withdrawal Market Exposure of All 36 Withdrawn FDA Oncology Accelerated Approvals ({wb['total_unverified_indication_years']:.2f} Indication-Years)",
                 fontsize=8.1, fontweight="bold", y=0.968)
    fig.text(0.50, 0.908,
             f"Dec 2026 Verbatim EMA EPAR Audit: EU= Same-indication active ({wb['ema_same_indication_active_n']}/36 [22.2%], {wb['ema_same_indication_active_drugs_n']} drugs); "
             f"EU† Different-indication only ({wb['ema_diff_indication_only_n']}/36 [38.9%]); – None ({wb['ema_no_active_auth_n']}/36 [38.9%]).\n"
             f"*JP* denotes molecule-level (any indication) historical PMDA approval ({wb['discordant_wd_pmda_approved_n']}/36 indications; {n_jp_drg}/{n_uniq_wd} unique drugs).",
             ha="center", fontsize=5.95, color="#475569")
    save_dual(fig, "Figure_3", copy_to_sub=True)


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
    ax3.set_ylabel("Primary-Completion-to-Withdrawal (mo)", fontsize=6.7, fontweight="bold")
    ax3.tick_params(labelsize=6.5)
    ax3.set_title(f"C. Post-Completion Interval ({fmt_p_jama_eq(wb['readout_to_withdrawal_pre_vs_post_p'])})", fontsize=6.4, fontweight="bold", loc="center", pad=6)
    ax3.grid(axis="y", color="#E2E8F0", lw=0.5, ls=":"); ax3.set_axisbelow(True)

    fig.suptitle("eFigure 1. OS Adjudication Concordance, Right-Censored Completion, and Completion-to-Withdrawal Interval", fontsize=7.8, fontweight="bold", y=0.955)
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

    wb = M["withdrawal_exposure_burden"]
    eu_same_pct = wb["ema_same_indication_active_pct"]
    eu_diff_pct = wb["ema_diff_indication_only_pct"]
    eu_none_pct = wb["ema_no_active_auth_pct"]
    ax1.barh(0.16, eu_same_pct, height=0.28, color="#B91C1C", edgecolor="white", lw=0.5)
    ax1.barh(0.16, eu_diff_pct, left=eu_same_pct, height=0.28, color=C_SKY, edgecolor="white", lw=0.5)
    ax1.barh(0.16, eu_none_pct, left=eu_same_pct + eu_diff_pct, height=0.28, color="#CBD5E1", edgecolor="white", lw=0.5)
    ax1.text(eu_same_pct / 2, 0.16, f"Same\n{eu_same_pct:.1f}%", ha="center", va="center", fontsize=5.3, color="white", fontweight="bold")
    ax1.text(eu_same_pct + eu_diff_pct / 2, 0.16, f"Diff. only {eu_diff_pct:.1f}%", ha="center", va="center", fontsize=5.4, color="#0B2E47", fontweight="bold")
    ax1.text(eu_same_pct + eu_diff_pct + eu_none_pct / 2, 0.16, f"None {eu_none_pct:.1f}%", ha="center", va="center", fontsize=5.4, color="#334155", fontweight="bold")

    n_uniq_wd = df_wd["inn"].str.strip().str.lower().nunique()
    n_jp_drg = df_wd.loc[df_wd["pmda_approved"] == 1, "inn"].str.strip().str.lower().nunique()
    jp_drg_pct = n_jp_drg / n_uniq_wd * 100.0
    ax1.barh(-0.18, jp_drg_pct, height=0.28, color=C_VERM, edgecolor="white", lw=0.5)
    ax1.text(jp_drg_pct / 2, -0.18, f"JP Mol.*: {jp_drg_pct:.1f}% ({n_jp_drg}/{n_uniq_wd})", ha="center", va="center", fontsize=5.7, color="white", fontweight="bold")

    ax1.set_yticks([2, 1, 0])
    ax1.set_yticklabels([f"EU EMA\n(N = {ema_tot} drugs)", f"Japan PMDA\n(2004–Feb 2026;\nn = {jp_den})", f"FDA-Withdrawn\n(EU Ind: n=36;\nJP* Mol: n={n_uniq_wd})"], fontsize=6.1, fontweight="bold")
    ax1.set_xlim(0, 104); ax1.set_xticks([0, 20, 40, 60, 80, 100])
    ax1.set_xlabel("Proportion of Cohort (%)", fontsize=7.1, fontweight="bold")
    ax1.tick_params(axis="x", labelsize=6.5)
    ax1.set_title("A. Harmonized Disposition & EU Indication Audit", fontsize=7.0, fontweight="bold", loc="left", pad=8)
    ax1.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":"); ax1.set_axisbelow(True)

    # Panel B: PROMOTE Common Cutoff (Feb 19, 2026) across n = 102 FDA-first drugs!
    ax2 = fig.add_subplot(gs[0, 1])
    drg_pw = df_drg[df_drg["in_pmda_archive_window"] == 1].copy()
    common_cut = pd.Timestamp("2026-02-19")
    orig_dt = pd.to_datetime(drg_pw["fda_orig_date"])
    ema_dt_s = pd.to_datetime(drg_pw["ema_auth_date"], errors="coerce")
    pmda_dt_s = pd.to_datetime(drg_pw["pmda_date"], errors="coerce")
    ema_ev_cc = (drg_pw["ema_status"].str.startswith("Authorised") | drg_pw["ema_status"].str.startswith("Withdrawn / Lapsed")) & ema_dt_s.notna() & (ema_dt_s <= common_cut)
    pmda_ev_cc = (drg_pw["pmda_approved"] == 1) & pmda_dt_s.notna() & (pmda_dt_s <= common_cut)
    ema_t_cc = np.where(ema_ev_cc, (ema_dt_s - orig_dt).dt.days / 30.4375, (common_cut - orig_dt).dt.days / 30.4375)
    pmda_t_cc = np.where(pmda_ev_cc, (pmda_dt_s - orig_dt).dt.days / 30.4375, (common_cut - orig_dt).dt.days / 30.4375)
    fda_first_cc = (ema_t_cc > 0) & (pmda_t_cc > 0)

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

    x_e, y_e = km_curve_pos(ema_t_cc[fda_first_cc], ema_ev_cc[fda_first_cc])
    x_p, y_p = km_curve_pos(pmda_t_cc[fda_first_cc], pmda_ev_cc[fda_first_cc])
    lags = M["r_4_5_3_cross_verification"]["transcontinental_lags"]
    ax2.plot(x_e, y_e, color=C_TEAL, lw=2.0, label=f"EU EMA (KM114 med {lags['common_cutoff_km114_ema_median_mo']:.2f} mo; signed {lags['common_cutoff_ema_median_mo']:.2f})")
    ax2.plot(x_p, y_p, color=C_ORANGE, lw=2.0, label=f"Japan PMDA (KM114 med {lags['common_cutoff_km114_pmda_median_mo']:.2f} mo; signed {lags['common_cutoff_pmda_median_mo']:.2f})")
    ax2.axhline(50, color="#94A3B8", ls=":", lw=0.75)

    p_hl_cc = fmt_p_jama_eq(lags["common_cutoff_paired_p"])
    p_cx_cc = fmt_p_jama_eq(lags["common_cutoff_20260219_cox_p"])
    ax2.text(82.5, 9.0,
             f"Common Cutoff (Feb 19, 2026):\n"
             f"Paired both-approved (n = {lags['common_cutoff_paired_both_n']}): {lags['common_cutoff_paired_pmda_median_mo']:.2f} vs {lags['common_cutoff_paired_ema_median_mo']:.2f} mo\n"
             f"HL diff: +{lags['common_cutoff_paired_hl_mo']:.2f} mo ({p_hl_cc})\n"
             f"FDA-first Cox (n = {lags['common_cutoff_20260219_n']}): HR = {lags['common_cutoff_20260219_cox_hr']:.2f}\n"
             f"(95% CI {lags['common_cutoff_20260219_cox_ci'][0]:.2f}–{lags['common_cutoff_20260219_cox_ci'][1]:.2f}; {p_cx_cc})",
             ha="right", va="bottom", fontsize=5.8, color=C_DARK,
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CBD5E1", lw=0.65, alpha=0.95))

    ax2.set_xlim(0, 84); ax2.set_ylim(0, 102)
    ax2.set_xticks([0, 12, 24, 36, 48, 60, 72, 84])
    ax2.set_xlabel("Months After Initial US FDA Approval (FDA-First Cohort)", fontsize=7.0, fontweight="bold")
    ax2.set_ylabel("Cumulative Authorization Probability (%)", fontsize=7.1, fontweight="bold")
    ax2.tick_params(labelsize=6.6)
    ax2.set_title("B. Subsequent Authorization (Feb 19, 2026 Cutoff)", fontsize=6.85, fontweight="bold", loc="left", pad=8)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=5.65)
    ax2.grid(color="#E2E8F0", lw=0.5, ls=":"); ax2.set_axisbelow(True)

    fig.suptitle("eFigure 2. Transcontinental US FDA, EU EMA, and Japan PMDA Divergence (Common Feb 19, 2026 Cutoff)", fontsize=8.0, fontweight="bold", y=0.958)
    fig.text(0.50, 0.020,
             f"EU indication-level audit (Dec 2026 EPARs): {wb['ema_same_indication_active_n']}/36 (22.2%) same-indication active, {wb['ema_diff_indication_only_n']}/36 (38.9%) different-indication only, {wb['ema_no_active_auth_n']}/36 (38.9%) none.\n"
             f"*JP Mol. denotes historical molecule-level (any indication) PMDA approval ({n_jp_drg}/{n_uniq_wd} unique drugs; {wb['discordant_wd_pmda_approved_n']}/36 withdrawn indications).",
             ha="center", fontsize=5.85, color="#475569")
    save_dual(fig, "Figure_S2", copy_to_sub=False)


# ==============================================================================
# NEW eFigure 3 (Figure_S3): Strict 1-to-1 Indication-Linked ESMO-MCBS (NO MODEL MIXING!)
# ==============================================================================
def make_efigure_3():
    fig = plt.figure(figsize=(W_IN, 4.75))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.12, 1.04], wspace=0.40, left=0.08, right=0.975, top=0.835, bottom=0.185)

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
    vals, los, his, lbls, cols, ntxts, f3txts = [], [], [], [], [], [], []
    for k, short, col in grp_order:
        rec = es_g[k]
        p, lo, hi = clopper_pearson_ci(rec["n_scb"], rec["n"])
        vals.append(p); los.append(p - lo); his.append(hi - p)
        lbls.append(f"{short}\n({rec['single_arm_pct']:.0f}% F3)")
        cols.append(col); ntxts.append(f"{rec['n_scb']}/{rec['n']}")

    ax1.bar(x, vals, width=0.58, color=cols, edgecolor="#1E242B", lw=0.5)
    ax1.errorbar(x, vals, yerr=[los, his], fmt="none", ecolor="#1E242B", elinewidth=0.9, capsize=2.8)
    ax1.axhline(es_g["Regular Approval Benchmark"]["scb_pct"], color=C_NAVY, ls="--", lw=0.8, alpha=0.65)
    for i, (p, hi, nt) in enumerate(zip(vals, his, ntxts)):
        y_txt = min(93.5, p + hi + 2.2)
        ax1.text(i, y_txt, f"{p:.1f}%\n({nt})", ha="center", va="bottom", fontsize=6.0, fontweight="bold")

    ax1.set_xticks(x); ax1.set_xticklabels(lbls, fontsize=5.85)
    ax1.set_ylim(0, 108)
    ax1.set_ylabel("ESMO-MCBS Substantial Benefit (%)", fontsize=7.2, fontweight="bold")
    ax1.tick_params(axis="y", labelsize=6.6)
    ax1.set_title(f"A. Strict 1-to-1 Linked Scorecards (N = {M['esmo_mcbs_clinical_value']['total_fda_scorable_included']})", fontsize=7.2, fontweight="bold", loc="left", pad=8)
    ax1.grid(axis="y", color="#E2E8F0", lw=0.5, ls=":"); ax1.set_axisbelow(True)

    # Panel B: CLEANLY SEPARATED MODELS (Zero mixing! Top = Form-3-adj Model n=517; Bottom = Non-Form-3 Subset n=416)
    ax2 = fig.add_subplot(gs[0, 1])
    es_r = M["r_4_5_3_cross_verification"]["esmo_mcbs_summary"]
    g_adj = es_r["glm_by_state_form3_adj"]
    g_nf3 = es_r["glm_non_form3_by_state"]
    f_items = [
        ("OS-Verif. AA vs Regular\n(Model 1, n = 517)",      g_adj["grp_fConverted (OS-Verified)"]["or"],     g_adj["grp_fConverted (OS-Verified)"]["ci_low"],     g_adj["grp_fConverted (OS-Verified)"]["ci_high"],     g_adj["grp_fConverted (OS-Verified)"]["p_cluster"],     C_TEAL),
        ("Surrogate AA vs Regular\n(Model 1, n = 517)",      g_adj["grp_fConverted (Surrogate-Only)"]["or"],  g_adj["grp_fConverted (Surrogate-Only)"]["ci_low"],  g_adj["grp_fConverted (Surrogate-Only)"]["ci_high"],  g_adj["grp_fConverted (Surrogate-Only)"]["p_cluster"],  C_SKY),
        ("Hematology vs Solid\n(Model 1, n = 517)",          g_adj["is_heme"]["or"],                          g_adj["is_heme"]["ci_low"],                          g_adj["is_heme"]["ci_high"],                          g_adj["is_heme"]["p_cluster"],                          C_GRAY),
        ("Single-Arm Form 3 vs RCT\n(Model 1, n = 517)",     g_adj["is_sa"]["or"],                            g_adj["is_sa"]["ci_low"],                            g_adj["is_sa"]["ci_high"],                            g_adj["is_sa"]["p_cluster"],                            C_VERM),
        ("OS-Verif. AA vs Regular\n(Non-Form-3, n = 416)",   g_nf3["grp_fConverted (OS-Verified)"]["or"],     g_nf3["grp_fConverted (OS-Verified)"]["ci_low"],     g_nf3["grp_fConverted (OS-Verified)"]["ci_high"],     g_nf3["grp_fConverted (OS-Verified)"]["p_cluster"],     C_NAVY),
        ("Surrogate AA vs Regular\n(Non-Form-3, n = 416)",   g_nf3["grp_fConverted (Surrogate-Only)"]["or"],  g_nf3["grp_fConverted (Surrogate-Only)"]["ci_low"],  g_nf3["grp_fConverted (Surrogate-Only)"]["ci_high"],  g_nf3["grp_fConverted (Surrogate-Only)"]["p_cluster"],  C_BLUE),
    ]
    yp = np.array([5.4, 4.4, 3.4, 2.4, 1.0, 0.0])
    ax2.axvline(1.0, color="#475569", ls="--", lw=0.85)
    ax2.axhline(1.70, color="#94A3B8", ls=":", lw=0.85)
    for yi, (lbl, est, lo, hi, pv, col) in zip(yp, f_items):
        ax2.plot([lo, hi], [yi, yi], color=col, lw=1.6)
        ax2.scatter([est], [yi], color=col, s=24, zorder=4, edgecolors="#1E242B", linewidths=0.45)
        p_s = fmt_p_jama_eq(pv)
        ax2.text(13.0, yi, f"{est:.2f} ({lo:.2f}–{hi:.2f})\n{p_s}", va="center", ha="left", fontsize=5.85,
                 fontweight="bold" if pv < 0.05 else "normal", color=C_DARK)

    ax2.set_xscale("log")
    ax2.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax2.set_xlim(0.012, 240.0); ax2.set_ylim(-0.6, 6.1)
    ax2.set_xticks([0.02, 0.05, 0.2, 1.0, 5.0, 10.0])
    ax2.set_xticklabels(["0.02", "0.05", "0.2", "1.0", "5.0", "10"], fontsize=6.3)
    ax2.set_yticks(yp); ax2.set_yticklabels([r[0] for r in f_items], fontsize=5.85)
    ax2.set_xlabel("Drug-Clustered Adjusted Odds Ratio for SCB (95% CI)", fontsize=6.8, fontweight="bold")
    ax2.set_title("B. Separate Drug-Clustered Logistic Models", fontsize=7.2, fontweight="bold", loc="left", pad=8)
    ax2.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":"); ax2.set_axisbelow(True)

    f_ong = es_r["fisher_by_state"]["Ongoing"]
    f_wd = es_r["fisher_by_state"]["Withdrawn"]
    nf3_ong = es_r["non_form3_by_state"]["Ongoing"]
    fig.suptitle("eFigure 3. Strict Indication-Linked ESMO-MCBS Clinical Value Audit (Form-3-Stratified)", fontsize=8.1, fontweight="bold", y=0.958)
    n_excl_esmo = M["esmo_mcbs_clinical_value"]["excluded_unmatched_or_superseded_aa_scorecards"]
    fig.text(0.50, 0.018,
             f"Exact Clopper–Pearson 95% CIs; % F3 = share graded on structurally grade-3-capped single-arm Form 3 ({n_excl_esmo} unmatched/superseded AA cards excluded).\n"
             f"Ongoing (0/{f_ong['n']}, 95% CI 0%–9.0%; 35/39 Form 3; non-Form-3 0/{nf3_ong['n']}) and Withdrawn (0/{f_wd['n']}, 95% CI 0%–60.2%) omitted from logistic models owing to 0 events.",
             ha="center", fontsize=5.85, color="#475569")
    save_dual(fig, "Figure_S3", copy_to_sub=False)


# ==============================================================================
# NEW eFigure 4 (Figure_S4): 20-Specification Multiverse Audit (old eFigure 3; xlim -2.5!)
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
    make_figure_1()
    make_figure_2()
    make_figure_3()
    make_efigure_1()
    make_efigure_2()
    make_efigure_3()
    make_efigure_4()
    print("final rebuilt Figures 1-3 + eFigures 1-4 successfully.")
