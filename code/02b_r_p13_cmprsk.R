#!/usr/bin/env Rscript
# FDA Oncology Accelerated Approvals (1992–2026) — final Independent R 4.5.3 Cross-Verification & Analytic Engine
# Upgrades (final):
#   1. Replaces non-convergent cmprsk::crr bootstrap (324/500 withdrawal failure) with
#      100% analytically convergent drug-clustered Fine-Gray modeling via
#      survival::finegray() + survival::coxph(..., weights = fgwt, cluster = inn)
#      across ALL 3 endpoints (Any Conversion, OS Conversion, Withdrawal) on BOTH
#      the primary unbiased baseline cohort (n = 202) and sensitivity linked-only (n = 200).
#   2. Adds Schoenfeld PH diagnostics on BOTH cause-specific Cox and Fine-Gray models,
#      piecewise time-split HRs (0-3 yr vs >3 yr) for Day-0 non-proportionality,
#      nonparametric 5-yr & 10-yr RMTL (integrated Aalen-Johansen CIF) differences with
#      drug-cluster bootstrap 95% CIs (100% convergence), and VanderWeele E-values.
#   3. Adds lead-time dose-response (>5 yr / 2-5 yr / 0-2 yr vs Post-AA/Nonstarter)
#      and Pre-FDORA-only (1992-2022, n = 160) competing-risks sensitivity models.
#   4. Promotes common-cutoff (Feb 19, 2026) tri-agency paired inference, n = 114
#      right-censored KM median wait times, and first-FDA-AA-date lag sensitivity.
#   5. Adds clean separate ESMO-MCBS logistic models (full cohort, Form-3-adjusted
#      lifecycle states, and strictly non-Form-3 randomized subset) + exact Clopper-Pearson CIs.

suppressPackageStartupMessages({
  library(cmprsk)
  library(survival)
  library(sandwich)
  library(lmtest)
  library(jsonlite)
})

base_dir <- Sys.getenv("STUDY_BASE_DIR", unset = getwd())
res_dir  <- file.path(base_dir, "_WORK", "03_results")
ver_dir  <- file.path(base_dir, "_WORK", "06_verification")

aa   <- read.csv(file.path(res_dir, "p13_master_aa_cohort.csv"), stringsAsFactors = FALSE)
drg  <- read.csv(file.path(res_dir, "p13_transcontinental_drugs.csv"), stringsAsFactors = FALSE)
esmo <- read.csv(file.path(res_dir, "p13_esmo_linked_scorecards.csv"), stringsAsFactors = FALSE)
wd   <- read.csv(file.path(res_dir, "p13_withdrawn_exposure.csv"), stringsAsFactors = FALSE)

get_cif_at <- function(ci_obj, grp_name, failcode, t_eval) {
  nm <- paste(grp_name, failcode)
  if (!nm %in% names(ci_obj)) return(0.0)
  tt <- ci_obj[[nm]]$time
  ee <- ci_obj[[nm]]$est
  idx <- which(tt <= t_eval)
  if (length(idx) == 0) return(0.0)
  return(round(ee[max(idx)] * 100, 2))
}

# Exact Clopper-Pearson 95% CI (%)
cp_ci_pct <- function(k, n) {
  if (n <= 0) return(c(0.0, 0.0))
  bt <- binom.test(k, n)$conf.int * 100
  return(c(round(bt[1], 1), round(bt[2], 1)))
}

# VanderWeele & Ding (2017) E-value for HR/sHR (rare/moderate event approximation using HR directly or sqrt transform)
calc_evalue_hr <- function(est, lo, hi, rare = FALSE) {
  # Convert protective ratios < 1 to >= 1
  if (est < 1) {
    rr <- 1 / est
    rr_ci <- if (hi < 1) 1 / hi else 1.0
  } else {
    rr <- est
    rr_ci <- if (lo > 1) lo else 1.0
  }
  if (!rare) {
    # Non-rare outcome transformation (VanderWeele & Ding 2017): RR* = (1 - 0.5^sqrt(HR)) / (1 - 0.5^(1/sqrt(HR)))
    tr <- function(h) (1 - 0.5^sqrt(h)) / (1 - 0.5^(1 / sqrt(h)))
    rr <- tr(rr)
    rr_ci <- if (rr_ci > 1) tr(rr_ci) else 1.0
  }
  ev <- rr + sqrt(rr * (rr - 1))
  ev_ci <- if (rr_ci > 1) rr_ci + sqrt(rr_ci * (rr_ci - 1)) else 1.0
  list(evalue_point = round(ev, 2), evalue_ci_bound = round(ev_ci, 2))
}

# 1. Overall 4-State Aalen-Johansen Competing-Risks CIF (3, 5, 10 yr)
ci_all <- cuminc(ftime = aa$fu_years, fstatus = aa$cr_state, cencode = 0)
cif_overall_5yr <- list(
  os_conv   = get_cif_at(ci_all, "1", 1, 5.0),
  surr_conv = get_cif_at(ci_all, "1", 2, 5.0),
  any_conv  = round(get_cif_at(ci_all, "1", 1, 5.0) + get_cif_at(ci_all, "1", 2, 5.0), 2),
  withdrawn = get_cif_at(ci_all, "1", 3, 5.0)
)
cif_overall_3yr <- list(
  os_conv   = get_cif_at(ci_all, "1", 1, 3.0),
  surr_conv = get_cif_at(ci_all, "1", 2, 3.0),
  any_conv  = round(get_cif_at(ci_all, "1", 1, 3.0) + get_cif_at(ci_all, "1", 2, 3.0), 2),
  withdrawn = get_cif_at(ci_all, "1", 3, 3.0)
)
cif_overall_10yr <- list(
  os_conv   = get_cif_at(ci_all, "1", 1, 10.0),
  surr_conv = get_cif_at(ci_all, "1", 2, 10.0),
  any_conv  = round(get_cif_at(ci_all, "1", 1, 10.0) + get_cif_at(ci_all, "1", 2, 10.0), 2),
  withdrawn = get_cif_at(ci_all, "1", 3, 10.0)
)

# Helper: extract robust drug-clustered coxph (used for both cause-specific Cox & analytic finegray()!)
extract_cox_robust <- function(fit, est_name = "hr") {
  s <- summary(fit)$coefficients
  out <- list()
  for (rn in rownames(s)) {
    b <- s[rn, "coef"]
    rse <- s[rn, "robust se"]
    item <- list(
      ci_low = round(exp(b - 1.96 * rse), 6),
      ci_high = round(exp(b + 1.96 * rse), 6),
      p_robust = round(s[rn, "Pr(>|z|)"], 6),
      p = round(s[rn, "Pr(>|z|)"], 6)
    )
    item[[est_name]] <- round(exp(b), 6)
    out[[rn]] <- item
  }
  return(out)
}

# Helper: 100% Analytically Convergent Drug-Clustered Fine-Gray via survival::finegray() + coxph(cluster=inn)
fit_fg_analytic <- function(df_in, status_factor_col, etype_str, formula_rhs = "uw + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd") {
  df_tmp <- df_in
  df_tmp$row_id_fg <- seq_len(nrow(df_tmp))
  fg_df <- finegray(as.formula(paste0("Surv(fu_years, ", status_factor_col, ") ~ .")),
                    data = df_tmp, etype = etype_str, id = row_id_fg)
  fit <- coxph(as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ ", formula_rhs)),
               data = fg_df, weights = fgwt, cluster = inn)
  res <- extract_cox_robust(fit, est_name = "shr")
  z_tab <- tryCatch(cox.zph(fit)$table, error = function(e) NULL)
  z_out <- list()
  if (!is.null(z_tab)) {
    for (rn in rownames(z_tab)) {
      z_out[[rn]] <- round(as.numeric(z_tab[rn, "p"]), 4)
    }
  }
  list(coefs = res, zph = z_out, fit = fit, fg_data = fg_df)
}

prep_cr_df <- function(df_in, treat_na_as_zero = FALSE) {
  d <- df_in
  if (treat_na_as_zero) {
    d$uw <- ifelse(!is.na(d$underway_at_aa) & d$underway_at_aa != "" & as.integer(d$underway_at_aa) == 1, 1L, 0L)
    d$uw_lbl <- ifelse(d$uw == 1, "Underway-at-AA", "Not-Underway-at-AA")
  } else {
    d$uw <- as.integer(d$underway_at_aa)
    d$uw_lbl <- ifelse(d$uw == 1, "Underway-at-AA", "Post-AA Initiated")
  }
  d$cr_any <- ifelse(d$cr_state %in% c(1, 2), 1L, ifelse(d$cr_state == 3, 2L, 0L))
  d$cr_any_f <- factor(d$cr_any, levels = c(0, 1, 2), labels = c("cens", "conv", "wd"))
  d$cr4_f    <- factor(d$cr_state, levels = c(0, 1, 2, 3), labels = c("cens", "os", "surr", "wd"))
  d$is_solid   <- as.integer(d$malignancy_class == "Solid Tumor")
  d$is_sa_piv  <- as.integer(d$pivotal_randomized == 0)
  d$is_bm      <- as.integer(d$biomarker_selected)
  d$is_bt      <- as.integer(d$era_code == 1)
  d$is_post_fd <- as.integer(d$era_code == 2)
  return(d)
}

# Rename keys from uw/is_solid/... to readable long names for JSON clarity while keeping compatibility
map_fg_names <- function(c_list) {
  nm_map <- c(
    uw = "underway_at_aa",
    is_solid = "solid_vs_heme",
    is_sa_piv = "single_arm_pivotal",
    is_bm = "biomarker_selected",
    is_bt = "breakthrough_era",
    is_post_fd = "post_fdora_era"
  )
  out <- list()
  for (k in names(c_list)) {
    nk <- if (k %in% names(nm_map)) nm_map[[k]] else k
    out[[nk]] <- c_list[[k]]
  }
  return(out)
}

# =====================================================================
# 2. PRIMARY UNBIASED BASELINE DAY-0 ASCERTAINABLE COHORT (n = 202)
#    (Retains duvelisib FL never-initiated & pralsetinib MTC 0-accrual
#     as Not-Underway at Day-0 to eliminate guarantee-time selection bias)
# =====================================================================
a202 <- prep_cr_df(aa[aa$ct_link_source != "Unlinked_PreCTgov", ], treat_na_as_zero = TRUE)
ci202 <- cuminc(ftime = a202$fu_years, fstatus = a202$cr_any, group = a202$uw_lbl, cencode = 0)
m202_uw <- matrix(c(
  sum(a202$uw[a202$era_code == 2] == 1), sum(a202$uw[a202$era_code == 2] == 0),
  sum(a202$uw[a202$era_code < 2] == 1),  sum(a202$uw[a202$era_code < 2] == 0)
), nrow = 2, byrow = TRUE)
ft202_uw <- fisher.test(m202_uw)

m202_uw_bt <- matrix(c(
  sum(a202$uw[a202$era_code == 2] == 1), sum(a202$uw[a202$era_code == 2] == 0),
  sum(a202$uw[a202$era_code == 1] == 1), sum(a202$uw[a202$era_code == 1] == 0)
), nrow = 2, byrow = TRUE)
ft202_uw_bt <- fisher.test(m202_uw_bt)

fg202_any_obj <- fit_fg_analytic(a202, "cr_any_f", "conv")
fg202_os_obj  <- fit_fg_analytic(a202, "cr4_f",    "os")
fg202_wd_obj  <- fit_fg_analytic(a202, "cr_any_f", "wd")

cox202_any <- coxph(Surv(fu_years, cr_any == 1) ~ uw + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = a202, cluster = inn)
cox202_os  <- coxph(Surv(fu_years, cr_state == 1) ~ uw + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = a202, cluster = inn)
cox202_wd  <- coxph(Surv(fu_years, cr_any == 2) ~ uw + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = a202, cluster = inn)

zph_info <- function(fit) {
  z <- cox.zph(fit)$table
  list(uw_p = round(as.numeric(z["uw", "p"]), 4), global_p = round(as.numeric(z["GLOBAL", "p"]), 4))
}

# Piecewise time-split Cox & Fine-Gray for Day-0 PH violation on n = 202
# Note: in [0, 3 yr], 0 conversions occurred in Not-Underway (complete separation -> HR undefined/infinite);
# we therefore report exact [0, 3 yr] event counts + Fisher P, finite >3 yr conditional HR/sHR,
# AND a finite 0-5 yr vs >5 yr split alongside the primary nonparametric 5-yr & 10-yr RMTL differences!
ev_0_3_uw <- sum(a202$uw == 1 & a202$cr_any == 1 & a202$fu_years <= 3.0)
ev_0_3_nu <- sum(a202$uw == 0 & a202$cr_any == 1 & a202$fu_years <= 3.0)
n_uw_202  <- sum(a202$uw == 1); n_nu_202 <- sum(a202$uw == 0)
ft_0_3 <- fisher.test(matrix(c(ev_0_3_uw, n_uw_202 - ev_0_3_uw, ev_0_3_nu, n_nu_202 - ev_0_3_nu), nrow = 2, byrow = TRUE))

a202_sp <- survSplit(Surv(fu_years, cr_any == 1) ~ ., data = a202, cut = c(3.0), episode = "tgroup")
a202_sp$uw_early <- a202_sp$uw * as.integer(a202_sp$tgroup == 1)
a202_sp$uw_late  <- a202_sp$uw * as.integer(a202_sp$tgroup == 2)
cox202_any_split <- coxph(Surv(tstart, fu_years, event) ~ uw_early + uw_late + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = a202_sp, cluster = inn)

fg202_any_sp_df <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., data = fg202_any_obj$fg_data, cut = c(3.0), episode = "tgroup")
fg202_any_sp_df$uw_early <- fg202_any_sp_df$uw * as.integer(fg202_any_sp_df$tgroup == 1)
fg202_any_sp_df$uw_late  <- fg202_any_sp_df$uw * as.integer(fg202_any_sp_df$tgroup == 2)
fg202_any_split <- coxph(Surv(fgstart, fgstop, fgstatus) ~ uw_early + uw_late + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = fg202_any_sp_df, weights = fgwt, cluster = inn)

# Finite 0-5 yr vs >5 yr split (both arms have conversions in both windows)
a202_sp5 <- survSplit(Surv(fu_years, cr_any == 1) ~ ., data = a202, cut = c(5.0), episode = "tgroup")
a202_sp5$uw_early <- a202_sp5$uw * as.integer(a202_sp5$tgroup == 1)
a202_sp5$uw_late  <- a202_sp5$uw * as.integer(a202_sp5$tgroup == 2)
cox202_any_split5 <- coxph(Surv(tstart, fu_years, event) ~ uw_early + uw_late + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = a202_sp5, cluster = inn)

fg202_any_sp5_df <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., data = fg202_any_obj$fg_data, cut = c(5.0), episode = "tgroup")
fg202_any_sp5_df$uw_early <- fg202_any_sp5_df$uw * as.integer(fg202_any_sp5_df$tgroup == 1)
fg202_any_sp5_df$uw_late  <- fg202_any_sp5_df$uw * as.integer(fg202_any_sp5_df$tgroup == 2)
fg202_any_split5 <- coxph(Surv(fgstart, fgstop, fgstatus) ~ uw_early + uw_late + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = fg202_any_sp5_df, weights = fgwt, cluster = inn)

# Nonparametric Restricted Mean Time Lost / Conversion Time (RMTL = integral_0^tau CIF(t) dt)
# for Any Conversion at tau = 5 yr & 10 yr (Day-0 Underway vs Not-Underway, n = 202)
# with 500-rep drug-cluster bootstrap 95% CI (100% convergence, zero PH assumption!)
calc_rmtl_cif <- function(tt, ee, tau) {
  # Step function integral of CIF(t) from 0 to tau (years spent in converted state by tau;
  # tau - RMTL = restricted mean conversion-free time!)
  keep <- which(tt <= tau)
  if (length(keep) == 0) return(0.0)
  t_pts <- c(0, tt[keep], tau)
  e_pts <- c(0, ee[keep])
  sum(diff(t_pts) * e_pts)
}
compute_rmtl_pair <- function(df_in, tau) {
  ci <- cuminc(ftime = df_in$fu_years, fstatus = df_in$cr_any, group = df_in$uw_lbl, cencode = 0)
  r1 <- if ("Underway-at-AA 1" %in% names(ci)) calc_rmtl_cif(ci[["Underway-at-AA 1"]]$time, ci[["Underway-at-AA 1"]]$est, tau) else 0.0
  r0 <- if ("Not-Underway-at-AA 1" %in% names(ci)) calc_rmtl_cif(ci[["Not-Underway-at-AA 1"]]$time, ci[["Not-Underway-at-AA 1"]]$est, tau) else 0.0
  c(rmtl_uw = r1, rmtl_not = r0, diff_rmtl = r1 - r0, rmst_free_uw = tau - r1, rmst_free_not = tau - r0)
}
rmtl5_pt  <- compute_rmtl_pair(a202, 5.0)
rmtl10_pt <- compute_rmtl_pair(a202, 10.0)
set.seed(20261229)
drugs_202 <- unique(a202$inn)
idx_202 <- split(seq_len(nrow(a202)), a202$inn)
B_rmtl <- 500
b5 <- numeric(B_rmtl); b10 <- numeric(B_rmtl)
for (bi in seq_len(B_rmtl)) {
  sd_b <- sample(drugs_202, length(drugs_202), replace = TRUE)
  db <- a202[unlist(idx_202[sd_b], use.names = FALSE), , drop = FALSE]
  b5[bi]  <- compute_rmtl_pair(db, 5.0)["diff_rmtl"]
  b10[bi] <- compute_rmtl_pair(db, 10.0)["diff_rmtl"]
}
rmtl_summary_202 <- list(
  tau5_yr = list(
    underway_converted_time_yr = round(as.numeric(rmtl5_pt["rmtl_uw"]), 2),
    not_underway_converted_time_yr = round(as.numeric(rmtl5_pt["rmtl_not"]), 2),
    diff_yr = round(as.numeric(rmtl5_pt["diff_rmtl"]), 2),
    ci_low_yr = round(as.numeric(quantile(b5, 0.025)), 2),
    ci_high_yr = round(as.numeric(quantile(b5, 0.975)), 2),
    p_boot = round(2 * pnorm(-abs(as.numeric(rmtl5_pt["diff_rmtl"]) / sd(b5))), 6)
  ),
  tau10_yr = list(
    underway_converted_time_yr = round(as.numeric(rmtl10_pt["rmtl_uw"]), 2),
    not_underway_converted_time_yr = round(as.numeric(rmtl10_pt["rmtl_not"]), 2),
    diff_yr = round(as.numeric(rmtl10_pt["diff_rmtl"]), 2),
    ci_low_yr = round(as.numeric(quantile(b10, 0.025)), 2),
    ci_high_yr = round(as.numeric(quantile(b10, 0.975)), 2),
    p_boot = round(2 * pnorm(-abs(as.numeric(rmtl10_pt["diff_rmtl"]) / sd(b10))), 6)
  )
)

# Time-dependent Cox on n = 202 (confirmatory trial initiated 0 -> 1 at start_minus_aa_months / 12)
a202$id_row <- seq_len(nrow(a202))
a202$init_yr <- ifelse(a202$uw == 1, 0,
                  ifelse(!is.na(a202$start_minus_aa_months) & a202$start_minus_aa_months != "" & !is.na(a202$underway_at_aa) & a202$underway_at_aa == 0,
                         as.numeric(a202$start_minus_aa_months) / 12.0, NA_real_))
td_rows <- list()
for (i in seq_len(nrow(a202))) {
  r <- a202[i, ]
  ft <- r$fu_years
  if (r$uw == 1) {
    td_rows[[length(td_rows) + 1]] <- data.frame(id = r$id_row, inn = r$inn, t1 = 0, t2 = ft, init = 1L, ev_any = as.integer(r$cr_any == 1), ev_wd = as.integer(r$cr_any == 2), is_solid = r$is_solid, is_sa_piv = r$is_sa_piv, is_bm = r$is_bm, is_bt = r$is_bt, is_post_fd = r$is_post_fd)
  } else if (is.na(r$init_yr) || r$init_yr >= ft) {
    td_rows[[length(td_rows) + 1]] <- data.frame(id = r$id_row, inn = r$inn, t1 = 0, t2 = ft, init = 0L, ev_any = as.integer(r$cr_any == 1), ev_wd = as.integer(r$cr_any == 2), is_solid = r$is_solid, is_sa_piv = r$is_sa_piv, is_bm = r$is_bm, is_bt = r$is_bt, is_post_fd = r$is_post_fd)
  } else {
    td_rows[[length(td_rows) + 1]] <- data.frame(id = r$id_row, inn = r$inn, t1 = 0, t2 = r$init_yr, init = 0L, ev_any = 0L, ev_wd = 0L, is_solid = r$is_solid, is_sa_piv = r$is_sa_piv, is_bm = r$is_bm, is_bt = r$is_bt, is_post_fd = r$is_post_fd)
    td_rows[[length(td_rows) + 1]] <- data.frame(id = r$id_row, inn = r$inn, t1 = r$init_yr, t2 = ft, init = 1L, ev_any = as.integer(r$cr_any == 1), ev_wd = as.integer(r$cr_any == 2), is_solid = r$is_solid, is_sa_piv = r$is_sa_piv, is_bm = r$is_bm, is_bt = r$is_bt, is_post_fd = r$is_post_fd)
  }
}
td_df <- do.call(rbind, td_rows)
cox_td_wd <- coxph(Surv(t1, t2, ev_wd) ~ init + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = td_df, cluster = inn)

# =====================================================================
# 3. SENSITIVITY LINKED-ONLY COHORT (n = 200) — ALSO 100% ANALYTIC FINE-GRAY
# =====================================================================
ct_sub <- prep_cr_df(aa[!is.na(aa$underway_at_aa) & aa$underway_at_aa != "", ], treat_na_as_zero = FALSE)
ci_uw <- cuminc(ftime = ct_sub$fu_years, fstatus = ct_sub$cr_any, group = ct_sub$uw_lbl, cencode = 0)
cif_underway_5yr <- list(
  `Underway-at-AA` = list(
    any_conv  = get_cif_at(ci_uw, "Underway-at-AA", 1, 5.0),
    withdrawn = get_cif_at(ci_uw, "Underway-at-AA", 2, 5.0)
  ),
  `Post-AA Initiated` = list(
    any_conv  = get_cif_at(ci_uw, "Post-AA Initiated", 1, 5.0),
    withdrawn = get_cif_at(ci_uw, "Post-AA Initiated", 2, 5.0)
  ),
  gray_p_any_conv  = round(as.numeric(ci_uw$Tests[1, "pv"]), 6),
  gray_p_withdrawn = round(as.numeric(ci_uw$Tests[2, "pv"]), 6)
)
fg200_any_obj <- fit_fg_analytic(ct_sub, "cr_any_f", "conv")
fg200_os_obj  <- fit_fg_analytic(ct_sub, "cr4_f",    "os")
fg200_wd_obj  <- fit_fg_analytic(ct_sub, "cr_any_f", "wd")

cox_any <- coxph(Surv(fu_years, cr_any == 1) ~ uw + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = ct_sub, cluster = inn)
cox_os  <- coxph(Surv(fu_years, cr_state == 1) ~ uw + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = ct_sub, cluster = inn)
cox_wd  <- coxph(Surv(fu_years, cr_any == 2) ~ uw + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = ct_sub, cluster = inn)

# Non-breast sensitivity (n = 202 and n = 200)
a202_nb <- a202[a202$is_breast_only == 0, ]
fg202_nb_obj <- fit_fg_analytic(a202_nb, "cr_any_f", "conv")

# =====================================================================
# 3b. LEAD-TIME DOSE-RESPONSE & PRE-FDORA-ONLY COHORT SENSITIVITY
# =====================================================================
a202$lead_f <- factor(a202$lead_time_stratum, levels = c("Post-AA / Nonstarter", "0-2 yr pre-AA", "2-5 yr pre-AA", ">5 yr pre-AA"))
a202$lead_ord <- as.integer(a202$lead_f) - 1L
fg202_lead_obj <- fit_fg_analytic(a202, "cr_any_f", "conv", formula_rhs = "lead_f + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd")
fg202_lead_trend_obj <- fit_fg_analytic(a202, "cr_any_f", "conv", formula_rhs = "lead_ord + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd")
cox202_lead <- coxph(Surv(fu_years, cr_any == 1) ~ lead_f + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = a202, cluster = inn)
cox202_lead_trend <- coxph(Surv(fu_years, cr_any == 1) ~ lead_ord + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = a202, cluster = inn)

lead_counts <- as.list(table(a202$lead_f))

# Pre-FDORA-only (1992-2022, n = 160 in n = 202)
a160_pre <- a202[a202$era_code < 2, ]
fg160_any_obj <- fit_fg_analytic(a160_pre, "cr_any_f", "conv", formula_rhs = "uw + is_solid + is_sa_piv + is_bm + is_bt")
fg160_os_obj  <- fit_fg_analytic(a160_pre, "cr4_f",    "os",   formula_rhs = "uw + is_solid + is_sa_piv + is_bm + is_bt")
fg160_wd_obj  <- fit_fg_analytic(a160_pre, "cr_any_f", "wd",   formula_rhs = "uw + is_solid + is_sa_piv + is_bm + is_bt")
cox160_any <- coxph(Surv(fu_years, cr_any == 1) ~ uw + is_solid + is_sa_piv + is_bm + is_bt, data = a160_pre, cluster = inn)
cox160_os  <- coxph(Surv(fu_years, cr_state == 1) ~ uw + is_solid + is_sa_piv + is_bm + is_bt, data = a160_pre, cluster = inn)
cox160_wd  <- coxph(Surv(fu_years, cr_any == 2) ~ uw + is_solid + is_sa_piv + is_bm + is_bt, data = a160_pre, cluster = inn)

# E-values for primary n = 202 findings
c202_any_l <- extract_cox_robust(cox202_any)
c202_os_l  <- extract_cox_robust(cox202_os)
c202_wd_l  <- extract_cox_robust(cox202_wd)
evalues_primary_202 <- list(
  day0_any_conv_shr = calc_evalue_hr(fg202_any_obj$coefs$uw$shr, fg202_any_obj$coefs$uw$ci_low, fg202_any_obj$coefs$uw$ci_high, rare = FALSE),
  day0_any_conv_hr  = calc_evalue_hr(c202_any_l$uw$hr, c202_any_l$uw$ci_low, c202_any_l$uw$ci_high, rare = FALSE),
  day0_os_conv_hr   = calc_evalue_hr(c202_os_l$uw$hr, c202_os_l$uw$ci_low, c202_os_l$uw$ci_high, rare = TRUE),
  solid_os_conv_shr = calc_evalue_hr(fg202_os_obj$coefs$is_solid$shr, fg202_os_obj$coefs$is_solid$ci_low, fg202_os_obj$coefs$is_solid$ci_high, rare = TRUE),
  solid_os_conv_hr  = calc_evalue_hr(c202_os_l$is_solid$hr, c202_os_l$is_solid$ci_low, c202_os_l$is_solid$ci_high, rare = TRUE)
)

# Purely Algorithmic Outcome-Blind Sensitivity Cox (zero PMR overrides!)
al_sub <- aa[!is.na(aa$algo_only_underway_at_aa) & aa$algo_only_underway_at_aa != "", ]
al_sub$uw_al <- as.integer(al_sub$algo_only_underway_at_aa)
al_sub$cr_any <- ifelse(al_sub$cr_state %in% c(1, 2), 1L, ifelse(al_sub$cr_state == 3, 2L, 0L))
al_sub$is_solid <- as.integer(al_sub$malignancy_class == "Solid Tumor")
al_sub$is_sa_piv <- as.integer(al_sub$pivotal_randomized == 0)
al_sub$is_bm <- as.integer(al_sub$biomarker_selected)
al_sub$is_bt <- as.integer(al_sub$era_code == 1)
al_sub$is_post_fd <- as.integer(al_sub$era_code == 2)
cox_any_algo <- coxph(Surv(fu_years, cr_any == 1) ~ uw_al + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = al_sub, cluster = inn)

# 3c. Right-Censored KM Time to Actual Confirmatory Primary Completion (Dec 14, 2026 cutoff!)
km_df <- aa[!is.na(aa$pcomp_km_time_yr) & aa$pcomp_km_time_yr != "", ]
km_df$t_pc <- as.numeric(km_df$pcomp_km_time_yr)
km_df$e_pc <- as.integer(km_df$pcomp_km_event)
sf_pc <- survfit(Surv(t_pc, e_pc) ~ 1, data = km_df)
sf_tab <- summary(sf_pc)$table
km_pcomp_summary <- list(
  n = as.integer(sf_tab["records"]),
  events = as.integer(sf_tab["events"]),
  median_yr = round(as.numeric(sf_tab["median"]), 2),
  ci_low_yr = round(as.numeric(sf_tab["0.95LCL"]), 2),
  ci_high_yr = round(as.numeric(sf_tab["0.95UCL"]), 2)
)

# 4. Dual-Engine OS-vs-Surrogate Concordance
conv <- aa[aa$status_2026 == "Converted", ]
y1 <- as.integer(conv$os_verified_engine_a)
y2 <- as.integer(conv$os_verified_adjudicated)
n_c <- length(y1)
a <- sum(y1 == 1 & y2 == 1); b <- sum(y1 == 1 & y2 == 0)
c0 <- sum(y1 == 0 & y2 == 1); d <- sum(y1 == 0 & y2 == 0)
po <- (a + d) / n_c
pe_k <- ((a + b) / n_c) * ((a + c0) / n_c) + ((c0 + d) / n_c) * ((b + d) / n_c)
kappa_val <- (po - pe_k) / (1 - pe_k)
pi1 <- ((a + b) + (a + c0)) / (2 * n_c)
ac1_val <- (po - 2 * pi1 * (1 - pi1)) / (1 - 2 * pi1 * (1 - pi1))

# 5. Pre-vs-Post FDORA Day-0 Underway-at-AA Fisher Exact Tests (n=200 & n=202)
m_uw <- matrix(c(
  sum(ct_sub$uw[ct_sub$era_code == 2] == 1), sum(ct_sub$uw[ct_sub$era_code == 2] == 0),
  sum(ct_sub$uw[ct_sub$era_code < 2] == 1),  sum(ct_sub$uw[ct_sub$era_code < 2] == 0)
), nrow = 2, byrow = TRUE)
ft_uw <- fisher.test(m_uw)

m_uw_bt <- matrix(c(
  sum(ct_sub$uw[ct_sub$era_code == 2] == 1), sum(ct_sub$uw[ct_sub$era_code == 2] == 0),
  sum(ct_sub$uw[ct_sub$era_code == 1] == 1), sum(ct_sub$uw[ct_sub$era_code == 1] == 0)
), nrow = 2, byrow = TRUE)
ft_uw_bt <- fisher.test(m_uw_bt)

# =====================================================================
# 6. TRANSCONTINENTAL EMA & PMDA APPROVAL LAGS (COMMON FEB 19, 2026 CUTOFF PRIMARY!)
# =====================================================================
ema_lags <- as.numeric(drg$ema_lag_from_orig_mo); ema_lags <- ema_lags[!is.na(ema_lags)]
wt_ema <- wilcox.test(ema_lags, mu = 0, conf.int = TRUE)
n_ema_pre_fda <- sum(ema_lags < 0)

drg_pw <- drg[drg$in_pmda_archive_window == 1, ]
pmda_lags <- as.numeric(drg_pw$pmda_lag_from_orig_mo); pmda_lags <- pmda_lags[!is.na(pmda_lags)]
wt_pmda <- wilcox.test(pmda_lags, mu = 0, conf.int = TRUE)
n_pmda_pre_fda <- sum(pmda_lags < 0)

ema_cutoff  <- as.Date("2026-12-09")
pmda_cutoff <- as.Date("2026-02-19")
common_cut  <- as.Date("2026-02-19")
orig_dt <- as.Date(drg_pw$fda_orig_date)
aa_dt_pw <- as.Date(drg_pw$aa_date)
ema_dt  <- as.Date(ifelse(drg_pw$ema_auth_date == "", NA, drg_pw$ema_auth_date))
pmda_dt <- as.Date(ifelse(drg_pw$pmda_date == "", NA, drg_pw$pmda_date))

# Common cutoff (Feb 19, 2026) events & times across all n = 114 window-eligible drugs
ema_ev_cc  <- ifelse(!is.na(ema_dt) & grepl("^(Authorised|Withdrawn / Lapsed)", drg_pw$ema_status) & ema_dt <= common_cut, 1L, 0L)
pmda_ev_cc <- ifelse(!is.na(pmda_dt) & drg_pw$pmda_approved == 1 & pmda_dt <= common_cut, 1L, 0L)
ema_t_cc   <- as.numeric(ifelse(ema_ev_cc == 1, ema_dt - orig_dt, common_cut - orig_dt)) / 30.4375
pmda_t_cc  <- as.numeric(ifelse(pmda_ev_cc == 1, pmda_dt - orig_dt, common_cut - orig_dt)) / 30.4375

# Approved-only signed lags within common cutoff (Feb 19, 2026)
ema_cc_lags  <- ema_t_cc[ema_ev_cc == 1]
pmda_cc_lags <- pmda_t_cc[pmda_ev_cc == 1]

# Paired both-approved by Feb 19, 2026
both_cc_mask <- (ema_ev_cc == 1) & (pmda_ev_cc == 1)
wt_pair_cc <- wilcox.test(pmda_t_cc[both_cc_mask], ema_t_cc[both_cc_mask], paired = TRUE, conf.int = TRUE)

# Right-censored KM median wait time across ALL n = 114 window-eligible drugs (common Feb 19, 2026 cutoff!)
# (Pre-FDA approvals occurred at t <= 0 -> treated as approved by t = 0.001 mo for nonparametric median wait-time CDF!)
km_ema_114_t  <- ifelse(ema_ev_cc == 1, pmax(0.001, ema_t_cc), pmax(0.001, ema_t_cc))
km_pmda_114_t <- ifelse(pmda_ev_cc == 1, pmax(0.001, pmda_t_cc), pmax(0.001, pmda_t_cc))
sf_ema_114  <- summary(survfit(Surv(km_ema_114_t, ema_ev_cc) ~ 1))$table
sf_pmda_114 <- summary(survfit(Surv(km_pmda_114_t, pmda_ev_cc) ~ 1))$table

# Strictly FDA-first common-cutoff paired Cox (n = 102) + KM medians on n = 102
ff_cc <- (ema_t_cc > 0) & (pmda_t_cc > 0)
df_cox_cc <- data.frame(
  inn    = c(drg_pw$inn[ff_cc], drg_pw$inn[ff_cc]),
  agency = factor(c(rep("EMA", sum(ff_cc)), rep("PMDA", sum(ff_cc))), levels = c("EMA", "PMDA")),
  time_m = c(ema_t_cc[ff_cc], pmda_t_cc[ff_cc]),
  event  = c(ema_ev_cc[ff_cc], pmda_ev_cc[ff_cc])
)
cox_cc <- coxph(Surv(time_m, event) ~ agency, data = df_cox_cc, cluster = inn)
sr_cc  <- summary(cox_cc)$coefficients
b_cc <- sr_cc[1, "coef"]; se_cc <- sr_cc[1, "robust se"]
sf_ema_102  <- summary(survfit(Surv(ema_t_cc[ff_cc], ema_ev_cc[ff_cc]) ~ 1))$table
sf_pmda_102 <- summary(survfit(Surv(pmda_t_cc[ff_cc], pmda_ev_cc[ff_cc]) ~ 1))$table

# Agency-specific cutoffs sensitivity (EMA Dec 9, 2026; PMDA Feb 19, 2026)
ema_ev  <- ifelse(!is.na(ema_dt) & grepl("^(Authorised|Withdrawn / Lapsed)", drg_pw$ema_status), 1L, 0L)
pmda_ev <- as.integer(drg_pw$pmda_approved)
ema_t_raw  <- as.numeric(ifelse(ema_ev == 1, ema_dt - orig_dt, ema_cutoff - orig_dt)) / 30.4375
pmda_t_raw <- as.numeric(ifelse(pmda_ev == 1, pmda_dt - orig_dt, pmda_cutoff - orig_dt)) / 30.4375
both <- drg_pw[!is.na(as.numeric(drg_pw$ema_lag_from_orig_mo)) & !is.na(as.numeric(drg_pw$pmda_lag_from_orig_mo)), ]
wt_pair <- wilcox.test(as.numeric(both$pmda_lag_from_orig_mo), as.numeric(both$ema_lag_from_orig_mo), paired = TRUE, conf.int = TRUE)
fda_first_mask <- (ema_t_raw > 0) & (pmda_t_raw > 0)
n_excl_pre_fda_cox <- sum(!fda_first_mask)
df_cox_reg <- data.frame(
  inn    = c(drg_pw$inn[fda_first_mask], drg_pw$inn[fda_first_mask]),
  agency = factor(c(rep("EMA", sum(fda_first_mask)), rep("PMDA", sum(fda_first_mask))), levels = c("EMA", "PMDA")),
  time_m = c(ema_t_raw[fda_first_mask], pmda_t_raw[fda_first_mask]),
  event  = c(ema_ev[fda_first_mask], pmda_ev[fda_first_mask])
)
cox_reg <- coxph(Surv(time_m, event) ~ agency, data = df_cox_reg, cluster = inn)
sr_reg  <- summary(cox_reg)$coefficients
b_r <- sr_reg[1, "coef"]; se_r <- sr_reg[1, "robust se"]
ema_in_pw_lags <- as.numeric(drg_pw$ema_lag_from_orig_mo); ema_in_pw_lags <- ema_in_pw_lags[!is.na(ema_in_pw_lags)]

# Sensitivity: Lags measured from FIRST FDA AA DATE (impact on 17 traditional-first multi-indication drugs)
ema_t_aa_cc  <- as.numeric(ifelse(ema_ev_cc == 1, ema_dt - aa_dt_pw, common_cut - aa_dt_pw)) / 30.4375
pmda_t_aa_cc <- as.numeric(ifelse(pmda_ev_cc == 1, pmda_dt - aa_dt_pw, common_cut - aa_dt_pw)) / 30.4375
both_aa_cc <- both_cc_mask
wt_pair_aa_cc <- wilcox.test(pmda_t_aa_cc[both_aa_cc], ema_t_aa_cc[both_aa_cc], paired = TRUE, conf.int = TRUE)
ff_aa_cc <- (ema_t_aa_cc > 0) & (pmda_t_aa_cc > 0)
df_cox_aa_cc <- data.frame(
  inn    = c(drg_pw$inn[ff_aa_cc], drg_pw$inn[ff_aa_cc]),
  agency = factor(c(rep("EMA", sum(ff_aa_cc)), rep("PMDA", sum(ff_aa_cc))), levels = c("EMA", "PMDA")),
  time_m = c(ema_t_aa_cc[ff_aa_cc], pmda_t_aa_cc[ff_aa_cc]),
  event  = c(ema_ev_cc[ff_aa_cc], pmda_ev_cc[ff_aa_cc])
)
cox_aa_cc <- coxph(Surv(time_m, event) ~ agency, data = df_cox_aa_cc, cluster = inn)
sr_aa_cc <- summary(cox_aa_cc)$coefficients
b_aa <- sr_aa_cc[1, "coef"]; se_aa <- sr_aa_cc[1, "robust se"]
trad17_pw <- drg_pw$is_trad_first_before_aa == 1

# =====================================================================
# 7. ESMO-MCBS CLINICAL VALUE MODELS (STRICTLY CLEANED, NON-MIXED!)
# =====================================================================
esmo$is_aa_num <- as.integer(esmo$is_aa)
esmo$is_heme   <- as.integer(esmo$esmo_domain == "Hematologic")
esmo$is_sa     <- as.integer(esmo$is_single_arm)

extract_glm <- function(ct) {
  out <- list()
  for (rn in rownames(ct)) {
    b <- ct[rn, 1]; se <- ct[rn, 2]; p <- ct[rn, 4]
    out[[rn]] <- list(
      or = round(exp(b), 6),
      ci_low = round(exp(b - 1.96 * se), 6),
      ci_high = round(exp(b + 1.96 * se), 6),
      p_cluster = round(p, 6)
    )
  }
  return(out)
}

# Model A: Full strictly linked cohort (N = nrow(esmo))
glm_esmo_bin <- glm(scb ~ is_aa_num + is_heme + is_sa, data = esmo, family = binomial())
ct_bin <- coeftest(glm_esmo_bin, vcov = vcovCL(glm_esmo_bin, cluster = esmo$inn))

# Model B1 & B2: Non-zero lifecycle states (unadjusted and adjusted for single-arm Form 3!)
esmo_nonzero_grps <- names(which(tapply(esmo$scb, esmo$pathway_group, sum) > 0))
esmo_glm_df <- esmo[esmo$pathway_group %in% esmo_nonzero_grps, ]
lvls <- intersect(c("Regular Approval Benchmark", "Converted (OS-Verified)", "Converted (Surrogate-Only)", "Ongoing", "Withdrawn"), esmo_nonzero_grps)
esmo_glm_df$grp_f <- factor(esmo_glm_df$pathway_group, levels = lvls)

glm_esmo_grp <- glm(scb ~ grp_f + is_heme, data = esmo_glm_df, family = binomial())
ct_grp <- coeftest(glm_esmo_grp, vcov = vcovCL(glm_esmo_grp, cluster = esmo_glm_df$inn))

glm_esmo_grp_adj <- glm(scb ~ grp_f + is_heme + is_sa, data = esmo_glm_df, family = binomial())
ct_grp_adj <- coeftest(glm_esmo_grp_adj, vcov = vcovCL(glm_esmo_grp_adj, cluster = esmo_glm_df$inn))

# Model C: Strictly Non-Form-3 (Randomized) subset (eliminates Form 3 structural grade-3 cap!)
esmo_nonf3 <- esmo[esmo$is_sa == 0, ]
glm_nonf3 <- glm(scb ~ is_aa_num + is_heme, data = esmo_nonf3, family = binomial())
ct_nonf3 <- coeftest(glm_nonf3, vcov = vcovCL(glm_nonf3, cluster = esmo_nonf3$inn))

esmo_nonf3_nz <- esmo_nonf3[esmo_nonf3$pathway_group %in% names(which(tapply(esmo_nonf3$scb, esmo_nonf3$pathway_group, sum) > 0)), ]
esmo_nonf3_nz$grp_f <- factor(esmo_nonf3_nz$pathway_group, levels = intersect(c("Regular Approval Benchmark", "Converted (OS-Verified)", "Converted (Surrogate-Only)"), unique(esmo_nonf3_nz$pathway_group)))
glm_nonf3_grp <- glm(scb ~ grp_f + is_heme, data = esmo_nonf3_nz, family = binomial())
ct_nonf3_grp <- coeftest(glm_nonf3_grp, vcov = vcovCL(glm_nonf3_grp, cluster = esmo_nonf3_nz$inn))

# Solid-only sensitivity
esmo_sol <- esmo[esmo$esmo_domain == "Solid", ]
glm_sol <- glm(scb ~ is_aa_num + is_sa, data = esmo_sol, family = binomial())
ct_sol  <- coeftest(glm_sol, vcov = vcovCL(glm_sol, cluster = esmo_sol$inn))

# Exact Fisher tests & Clopper-Pearson 95% CIs by state (All + Non-Form-3 subset!)
reg_scb <- sum(esmo$scb[esmo$pathway_group == "Regular Approval Benchmark"])
reg_n   <- sum(esmo$pathway_group == "Regular Approval Benchmark")
reg_nf3_scb <- sum(esmo_nonf3$scb[esmo_nonf3$pathway_group == "Regular Approval Benchmark"])
reg_nf3_n   <- sum(esmo_nonf3$pathway_group == "Regular Approval Benchmark")

fisher_by_state <- list()
non_form3_by_state <- list()
for (st_nm in c("Regular Approval Benchmark", "Converted (OS-Verified)", "Converted (Surrogate-Only)", "Ongoing", "Withdrawn")) {
  sub_g <- esmo[esmo$pathway_group == st_nm, ]
  if (nrow(sub_g) > 0 && st_nm != "Regular Approval Benchmark") {
    k_g <- sum(sub_g$scb); n_g <- nrow(sub_g)
    ft <- fisher.test(matrix(c(k_g, n_g - k_g, reg_scb, reg_n - reg_scb), nrow = 2, byrow = TRUE))
    fisher_by_state[[st_nm]] <- list(
      k = k_g, n = n_g, pct = round(k_g / n_g * 100, 1),
      ci95 = cp_ci_pct(k_g, n_g),
      or = round(as.numeric(ft$estimate), 3),
      p = round(as.numeric(ft$p.value), 6)
    )
  }
  sub_nf <- esmo_nonf3[esmo_nonf3$pathway_group == st_nm, ]
  if (nrow(sub_nf) > 0) {
    kn <- sum(sub_nf$scb); nn <- nrow(sub_nf)
    pv <- if (st_nm == "Regular Approval Benchmark") NA else round(as.numeric(fisher.test(matrix(c(kn, nn - kn, reg_nf3_scb, reg_nf3_n - reg_nf3_scb), nrow = 2, byrow = TRUE))$p.value), 6)
    non_form3_by_state[[st_nm]] <- list(k = kn, n = nn, pct = round(kn / nn * 100, 1), ci95 = cp_ci_pct(kn, nn), p_vs_reg = pv)
  }
}

# Withdrawal exposure Pre- vs Post-FDORA Withdrawal Period Wilcoxon
wd_pre  <- wd$fu_years[grepl("^Pre-FDORA", wd$wd_era)]
wd_post <- wd$fu_years[grepl("^Post-FDORA", wd$wd_era)]
wt_wd <- wilcox.test(wd_post, wd_pre, conf.int = TRUE)

# =====================================================================
# 8. CLUSTERING, PAST-DATED PCOMP, & ALGORITHMIC COMMON-SAMPLE SENSITIVITIES
# =====================================================================
ct_ord <- ct_sub[order(ct_sub$aa_date), ]
u_tr1 <- ct_ord[!duplicated(ct_ord$ct_nct), ]
m_tr1 <- matrix(c(
  sum(u_tr1$uw[u_tr1$era_code == 2] == 1), sum(u_tr1$uw[u_tr1$era_code == 2] == 0),
  sum(u_tr1$uw[u_tr1$era_code < 2] == 1),  sum(u_tr1$uw[u_tr1$era_code < 2] == 0)
), nrow = 2, byrow = TRUE)
ft_tr1 <- fisher.test(m_tr1)
cox_tr1_any <- coxph(Surv(fu_years, cr_any == 1) ~ uw + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = u_tr1, cluster = inn)

km_ord <- km_df[order(km_df$aa_date), ]
km_u1 <- km_ord[!duplicated(km_ord$ct_nct), ]
sf_u1_tab <- summary(survfit(Surv(t_pc, e_pc) ~ 1, data = km_u1))$table

wd_drg_med <- aggregate(fu_years ~ inn + wd_era, data = wd, FUN = median)
wt_wd_drg <- wilcox.test(
  wd_drg_med$fu_years[grepl("^Post-FDORA", wd_drg_med$wd_era)],
  wd_drg_med$fu_years[grepl("^Pre-FDORA", wd_drg_med$wd_era)],
  conf.int = TRUE
)

km_past <- km_df
past_mask <- (km_past$e_pc == 0) & !is.na(km_past$ct_primary_completion) & (km_past$ct_primary_completion != "") & (as.Date(km_past$ct_primary_completion) <= as.Date("2026-12-14"))
km_past$e_pc_sens <- ifelse(past_mask, 1L, km_past$e_pc)
km_past$t_pc_sens <- ifelse(past_mask, pmax(0.01, as.numeric(as.Date(km_past$ct_primary_completion) - as.Date(km_past$aa_date)) / 365.25), km_past$t_pc)
sf_past_tab <- summary(survfit(Surv(t_pc_sens, e_pc_sens) ~ 1, data = km_past))$table

both_al <- aa[!is.na(aa$underway_at_aa) & aa$underway_at_aa != "" & !is.na(aa$algo_only_underway_at_aa) & aa$algo_only_underway_at_aa != "", ]
both_al$uw_pmr <- as.integer(both_al$underway_at_aa)
both_al$uw_al  <- as.integer(both_al$algo_only_underway_at_aa)
both_al$cr_any <- ifelse(both_al$cr_state %in% c(1, 2), 1L, ifelse(both_al$cr_state == 3, 2L, 0L))
both_al$is_solid <- as.integer(both_al$malignancy_class == "Solid Tumor")
both_al$is_sa_piv <- as.integer(both_al$pivotal_randomized == 0)
both_al$is_bm <- as.integer(both_al$biomarker_selected)
both_al$is_bt <- as.integer(both_al$era_code == 1)
both_al$is_post_fd <- as.integer(both_al$era_code == 2)
cox_al_com  <- coxph(Surv(fu_years, cr_any == 1) ~ uw_al  + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = both_al, cluster = inn)
cox_pmr_com <- coxph(Surv(fu_years, cr_any == 1) ~ uw_pmr + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = both_al, cluster = inn)

out <- list(
  r_version = R.version.string,
  n_aa = nrow(aa),
  n_ctgov_linked = nrow(ct_sub),
  n_baseline_ascertainable = nrow(a202),
  cif_overall_3yr  = cif_overall_3yr,
  cif_overall_5yr  = cif_overall_5yr,
  cif_overall_10yr = cif_overall_10yr,
  cif_underway_5yr = cif_underway_5yr,
  # PRIMARY n = 202 full 6-column analytic drug-clustered models
  fine_gray_202_any_conversion = map_fg_names(fg202_any_obj$coefs),
  fine_gray_202_os_conversion  = map_fg_names(fg202_os_obj$coefs),
  fine_gray_202_withdrawal     = map_fg_names(fg202_wd_obj$coefs),
  fine_gray_202_zph = list(any = fg202_any_obj$zph, os = fg202_os_obj$zph, wd = fg202_wd_obj$zph),
  cox_202_any_conv   = extract_cox_robust(cox202_any),
  cox_202_os_conv    = extract_cox_robust(cox202_os),
  cox_202_withdrawal = extract_cox_robust(cox202_wd),
  fine_gray_202_non_breast_conv = map_fg_names(fg202_nb_obj$coefs),
  # PH-violation remedies (exact 0-3 yr separation + finite >3 yr, finite 0-5 vs >5 yr, & nonparametric RMTL) + E-values
  day0_piecewise_split_202 = list(
    early_0_3yr_separation = list(
      underway_events = as.integer(ev_0_3_uw),
      underway_n = as.integer(n_uw_202),
      not_underway_events = as.integer(ev_0_3_nu),
      not_underway_n = as.integer(n_nu_202),
      fisher_p = round(as.numeric(ft_0_3$p.value), 6),
      note = "Complete separation (0 conversions in Not-Underway during years 0-3); finite hazard ratio estimable after year 3 or with 5-year cutpoint."
    ),
    cox_any_conv = list(
      late_gt3yr  = extract_cox_robust(cox202_any_split)$uw_late,
      early_0_5yr = extract_cox_robust(cox202_any_split5)$uw_early,
      late_gt5yr  = extract_cox_robust(cox202_any_split5)$uw_late
    ),
    fg_any_conv = list(
      late_gt3yr  = extract_cox_robust(fg202_any_split, "shr")$uw_late,
      early_0_5yr = extract_cox_robust(fg202_any_split5, "shr")$uw_early,
      late_gt5yr  = extract_cox_robust(fg202_any_split5, "shr")$uw_late
    )
  ),
  day0_rmtl_202 = rmtl_summary_202,
  evalues_primary_202 = evalues_primary_202,
  # Lead-time dose-response & Pre-FDORA-only cohort sensitivity
  lead_time_dose_response_202 = list(
    counts = lead_counts,
    fg_any_conv = fg202_lead_obj$coefs,
    fg_trend_p  = fg202_lead_trend_obj$coefs$lead_ord$p,
    cox_any_conv = extract_cox_robust(cox202_lead),
    cox_trend_p  = extract_cox_robust(cox202_lead_trend)$lead_ord$p_robust
  ),
  pre_fdora_only_160 = list(
    n = nrow(a160_pre),
    fg_any_conv_uw = fg160_any_obj$coefs$uw,
    fg_os_conv_uw  = fg160_os_obj$coefs$uw,
    fg_wd_uw       = fg160_wd_obj$coefs$uw,
    cox_any_conv_uw = extract_cox_robust(cox160_any)$uw,
    cox_os_conv_uw  = extract_cox_robust(cox160_os)$uw,
    cox_wd_uw       = extract_cox_robust(cox160_wd)$uw
  ),
  # Sensitivity n = 200 (also 100% analytic Fine-Gray!)
  fine_gray_any_conversion = map_fg_names(fg200_any_obj$coefs),
  fine_gray_os_conversion  = map_fg_names(fg200_os_obj$coefs),
  fine_gray_withdrawal     = map_fg_names(fg200_wd_obj$coefs),
  fine_gray_non_breast_conv = map_fg_names(fg202_nb_obj$coefs),
  cox_clustered_any_conv   = extract_cox_robust(cox_any),
  cox_clustered_os_conv    = extract_cox_robust(cox_os),
  cox_clustered_withdrawal = extract_cox_robust(cox_wd),
  cox_clustered_any_conv_pure_algo_sensitivity = extract_cox_robust(cox_any_algo),
  km_pcomp_summary = km_pcomp_summary,
  dual_engine_concordance = list(
    n = n_c,
    agreement_pct = round(po * 100, 2),
    kappa = round(kappa_val, 4),
    ac1 = round(ac1_val, 4)
  ),
  underway_fdora_fisher = list(
    or = if (is.finite(as.numeric(ft_uw$estimate))) round(as.numeric(ft_uw$estimate), 3) else NULL,
    or_infinite = !is.finite(as.numeric(ft_uw$estimate)),
    ci_low = round(as.numeric(ft_uw$conf.int[1]), 3),
    ci_high = if (is.finite(as.numeric(ft_uw$conf.int[2]))) round(as.numeric(ft_uw$conf.int[2]), 3) else NULL,
    p = round(as.numeric(ft_uw$p.value), 6)
  ),
  underway_post_vs_breakthrough_fisher = list(
    or = if (is.finite(as.numeric(ft_uw_bt$estimate))) round(as.numeric(ft_uw_bt$estimate), 3) else NULL,
    or_infinite = !is.finite(as.numeric(ft_uw_bt$estimate)),
    ci_low = round(as.numeric(ft_uw_bt$conf.int[1]), 3),
    ci_high = if (is.finite(as.numeric(ft_uw_bt$conf.int[2]))) round(as.numeric(ft_uw_bt$conf.int[2]), 3) else NULL,
    p = round(as.numeric(ft_uw_bt$p.value), 6)
  ),
  transcontinental_lags = list(
    # Full-period agency-specific (secondary descriptive)
    ema_n = length(ema_lags),
    ema_pre_fda_n = as.integer(n_ema_pre_fda),
    ema_median_mo = round(median(ema_lags), 2),
    ema_iqr = round(as.numeric(quantile(ema_lags, c(0.25, 0.75))), 2),
    ema_hl_mo = round(as.numeric(wt_ema$estimate), 2),
    ema_hl_ci = round(as.numeric(wt_ema$conf.int), 2),
    ema_wilcox_p = round(as.numeric(wt_ema$p.value), 6),
    pmda_n = length(pmda_lags),
    pmda_pre_fda_n = as.integer(n_pmda_pre_fda),
    pmda_median_mo = round(median(pmda_lags), 2),
    pmda_iqr = round(as.numeric(quantile(pmda_lags, c(0.25, 0.75))), 2),
    pmda_hl_mo = round(as.numeric(wt_pmda$estimate), 2),
    pmda_hl_ci = round(as.numeric(wt_pmda$conf.int), 2),
    pmda_wilcox_p = round(as.numeric(wt_pmda$p.value), 6),
    # PRIMARY Common-Cutoff Feb 19, 2026 metrics across n = 114 window-eligible drugs
    common_cutoff_date = "2026-02-19",
    common_cutoff_window_n = nrow(drg_pw),
    common_cutoff_ema_approved_n = as.integer(sum(ema_ev_cc)),
    common_cutoff_ema_approved_pct = round(mean(ema_ev_cc) * 100, 1),
    common_cutoff_ema_median_mo = round(median(ema_cc_lags), 2),
    common_cutoff_ema_iqr = round(as.numeric(quantile(ema_cc_lags, c(0.25, 0.75))), 2),
    common_cutoff_pmda_approved_n = as.integer(sum(pmda_ev_cc)),
    common_cutoff_pmda_approved_pct = round(mean(pmda_ev_cc) * 100, 1),
    common_cutoff_pmda_median_mo = round(median(pmda_cc_lags), 2),
    common_cutoff_pmda_iqr = round(as.numeric(quantile(pmda_cc_lags, c(0.25, 0.75))), 2),
    common_cutoff_km114_ema_median_mo = round(as.numeric(sf_ema_114["median"]), 2),
    common_cutoff_km114_ema_ci = c(round(as.numeric(sf_ema_114["0.95LCL"]), 2), round(as.numeric(sf_ema_114["0.95UCL"]), 2)),
    common_cutoff_km114_pmda_median_mo = round(as.numeric(sf_pmda_114["median"]), 2),
    common_cutoff_km114_pmda_ci = c(round(as.numeric(sf_pmda_114["0.95LCL"]), 2), round(as.numeric(sf_pmda_114["0.95UCL"]), 2)),
    common_cutoff_km102_ema_median_mo = round(as.numeric(sf_ema_102["median"]), 2),
    common_cutoff_km102_ema_ci = c(round(as.numeric(sf_ema_102["0.95LCL"]), 2), round(as.numeric(sf_ema_102["0.95UCL"]), 2)),
    common_cutoff_km102_pmda_median_mo = round(as.numeric(sf_pmda_102["median"]), 2),
    common_cutoff_km102_pmda_ci = c(round(as.numeric(sf_pmda_102["0.95LCL"]), 2), round(as.numeric(sf_pmda_102["0.95UCL"]), 2)),
    common_cutoff_paired_both_n = as.integer(sum(both_cc_mask)),
    common_cutoff_paired_ema_median_mo = round(median(ema_t_cc[both_cc_mask]), 2),
    common_cutoff_paired_ema_iqr = round(as.numeric(quantile(ema_t_cc[both_cc_mask], c(0.25, 0.75))), 2),
    common_cutoff_paired_pmda_median_mo = round(median(pmda_t_cc[both_cc_mask]), 2),
    common_cutoff_paired_pmda_iqr = round(as.numeric(quantile(pmda_t_cc[both_cc_mask], c(0.25, 0.75))), 2),
    common_cutoff_paired_hl_mo = round(as.numeric(wt_pair_cc$estimate), 2),
    common_cutoff_paired_hl_ci = round(as.numeric(wt_pair_cc$conf.int), 2),
    common_cutoff_paired_p = round(as.numeric(wt_pair_cc$p.value), 6),
    common_cutoff_20260219_n = as.integer(sum(ff_cc)),
    common_cutoff_20260219_ema_ev = as.integer(sum(ema_ev_cc[ff_cc])),
    common_cutoff_20260219_pmda_ev = as.integer(sum(pmda_ev_cc[ff_cc])),
    common_cutoff_20260219_cox_hr = round(exp(b_cc), 6),
    common_cutoff_20260219_cox_ci = c(round(exp(b_cc - 1.96 * se_cc), 6), round(exp(b_cc + 1.96 * se_cc), 6)),
    common_cutoff_20260219_cox_p  = round(as.numeric(sr_cc[1, "Pr(>|z|)"]), 6),
    # Agency-specific paired sensitivity
    paired_both_n = nrow(both),
    paired_both_ema_median_mo = round(median(as.numeric(both$ema_lag_from_orig_mo)), 2),
    paired_both_ema_iqr = round(as.numeric(quantile(as.numeric(both$ema_lag_from_orig_mo), c(0.25, 0.75))), 2),
    paired_both_pmda_median_mo = round(median(as.numeric(both$pmda_lag_from_orig_mo)), 2),
    paired_both_pmda_iqr = round(as.numeric(quantile(as.numeric(both$pmda_lag_from_orig_mo), c(0.25, 0.75))), 2),
    ema_in_pmda_win_n = length(ema_in_pw_lags),
    ema_in_pmda_win_median_mo = round(median(ema_in_pw_lags), 2),
    ema_in_pmda_win_iqr = round(as.numeric(quantile(ema_in_pw_lags, c(0.25, 0.75))), 2),
    paired_pmda_minus_ema_hl_mo = round(as.numeric(wt_pair$estimate), 2),
    paired_pmda_minus_ema_p = round(as.numeric(wt_pair$p.value), 6),
    paired_cox_fda_first_n = as.integer(sum(fda_first_mask)),
    paired_cox_excl_pre_fda_n = as.integer(n_excl_pre_fda_cox),
    paired_cox_pmda_vs_ema_hr = round(exp(b_r), 6),
    paired_cox_pmda_vs_ema_ci = c(round(exp(b_r - 1.96 * se_r), 6), round(exp(b_r + 1.96 * se_r), 6)),
    paired_cox_pmda_vs_ema_p  = round(as.numeric(sr_reg[1, "Pr(>|z|)"]), 6),
    # First-FDA-AA-date sensitivity (17 traditional-first drugs)
    first_aa_date_sensitivity = list(
      n_trad_first_total = as.integer(sum(drg$is_trad_first_before_aa == 1)),
      n_trad_first_in_pmda_win = as.integer(sum(trad17_pw)),
      paired_both_n = as.integer(sum(both_aa_cc)),
      paired_ema_median_mo = round(median(ema_t_aa_cc[both_aa_cc]), 2),
      paired_pmda_median_mo = round(median(pmda_t_aa_cc[both_aa_cc]), 2),
      paired_hl_mo = round(as.numeric(wt_pair_aa_cc$estimate), 2),
      paired_p = round(as.numeric(wt_pair_aa_cc$p.value), 6),
      cox_n = as.integer(sum(ff_aa_cc)),
      cox_hr = round(exp(b_aa), 6),
      cox_ci = c(round(exp(b_aa - 1.96 * se_aa), 6), round(exp(b_aa + 1.96 * se_aa), 6)),
      cox_p  = round(as.numeric(sr_aa_cc[1, "Pr(>|z|)"]), 6)
    )
  ),
  day0_ascertainable_202 = list(
    n = nrow(a202),
    n_underway = as.integer(sum(a202$uw == 1)),
    n_not_underway = as.integer(sum(a202$uw == 0)),
    post_fdora_k = as.integer(m202_uw[1, 1]),
    post_fdora_n = as.integer(sum(m202_uw[1, ])),
    pre_fdora_k = as.integer(m202_uw[2, 1]),
    pre_fdora_n = as.integer(sum(m202_uw[2, ])),
    fisher_p = round(as.numeric(ft202_uw$p.value), 6),
    fisher_vs_bt_p = round(as.numeric(ft202_uw_bt$p.value), 6),
    cif_5yr = list(
      underway_any_conv = get_cif_at(ci202, "Underway-at-AA", 1, 5.0),
      not_underway_any_conv = get_cif_at(ci202, "Not-Underway-at-AA", 1, 5.0),
      gray_p_any_conv = round(as.numeric(ci202$Tests[1, "pv"]), 6),
      underway_withdrawn = get_cif_at(ci202, "Underway-at-AA", 2, 5.0),
      not_underway_withdrawn = get_cif_at(ci202, "Not-Underway-at-AA", 2, 5.0),
      gray_p_withdrawn = round(as.numeric(ci202$Tests[2, "pv"]), 6)
    ),
    fine_gray_any_conv_uw = fg202_any_obj$coefs$uw,
    fine_gray_os_conv_uw  = fg202_os_obj$coefs$uw,
    fine_gray_withdrawn_uw = fg202_wd_obj$coefs$uw,
    cox_any_conv_uw = c202_any_l$uw,
    cox_os_conv_uw  = c202_os_l$uw,
    cox_withdrawn_uw = c202_wd_l$uw,
    ph_zph_200 = list(any = zph_info(cox_any), os = zph_info(cox_os), wd = zph_info(cox_wd)),
    ph_zph_202 = list(any = zph_info(cox202_any), os = zph_info(cox202_os), wd = zph_info(cox202_wd)),
    time_dependent_cox_wd = extract_cox_robust(cox_td_wd)$init,
    time_dependent_pre_init_conv_events = as.integer(sum(td_df$ev_any[td_df$init == 0])),
    time_dependent_pre_init_wd_events   = as.integer(sum(td_df$ev_wd[td_df$init == 0]))
  ),
  clustering_sensitivities = list(
    one_obs_per_trial_n = nrow(u_tr1),
    one_obs_per_trial_post_k = as.integer(m_tr1[1, 1]),
    one_obs_per_trial_post_n = as.integer(sum(m_tr1[1, ])),
    one_obs_per_trial_pre_k  = as.integer(m_tr1[2, 1]),
    one_obs_per_trial_pre_n  = as.integer(sum(m_tr1[2, ])),
    one_obs_per_trial_fisher_p = round(as.numeric(ft_tr1$p.value), 6),
    one_obs_per_trial_cox_any_uw = extract_cox_robust(cox_tr1_any)$uw,
    one_obs_per_trial_km_n = as.integer(sf_u1_tab["records"]),
    one_obs_per_trial_km_events = as.integer(sf_u1_tab["events"]),
    one_obs_per_trial_km_median_yr = round(as.numeric(sf_u1_tab["median"]), 2),
    one_obs_per_trial_km_ci_low_yr = round(as.numeric(sf_u1_tab["0.95LCL"]), 2),
    one_obs_per_trial_km_ci_high_yr = round(as.numeric(sf_u1_tab["0.95UCL"]), 2),
    drug_level_wd_n_pre = as.integer(sum(grepl("^Pre-FDORA", wd_drg_med$wd_era))),
    drug_level_wd_n_post = as.integer(sum(grepl("^Post-FDORA", wd_drg_med$wd_era))),
    drug_level_wd_pre_med_yr = round(median(wd_drg_med$fu_years[grepl("^Pre-FDORA", wd_drg_med$wd_era)]), 2),
    drug_level_wd_post_med_yr = round(median(wd_drg_med$fu_years[grepl("^Post-FDORA", wd_drg_med$wd_era)]), 2),
    drug_level_wd_wilcox_p = round(as.numeric(wt_wd_drg$p.value), 6)
  ),
  pcomp_past_est_sensitivity = list(
    n_past_non_actual = as.integer(sum(past_mask)),
    events = as.integer(sf_past_tab["events"]),
    median_yr = round(as.numeric(sf_past_tab["median"]), 2),
    ci_low_yr = round(as.numeric(sf_past_tab["0.95LCL"]), 2),
    ci_high_yr = round(as.numeric(sf_past_tab["0.95UCL"]), 2)
  ),
  algo_common_sample = list(
    algo_total_n = nrow(al_sub),
    common_n = nrow(both_al),
    agree_n = as.integer(sum(both_al$uw_pmr == both_al$uw_al)),
    agree_pct = round(mean(both_al$uw_pmr == both_al$uw_al) * 100, 1),
    agree_conv_pct = round(mean(both_al$uw_pmr[both_al$status_2026 == "Converted"] == both_al$uw_al[both_al$status_2026 == "Converted"]) * 100, 1),
    agree_wd_pct   = round(mean(both_al$uw_pmr[both_al$status_2026 == "Withdrawn"] == both_al$uw_al[both_al$status_2026 == "Withdrawn"]) * 100, 1),
    agree_ong_pct  = round(mean(both_al$uw_pmr[both_al$status_2026 == "Ongoing"]   == both_al$uw_al[both_al$status_2026 == "Ongoing"]) * 100, 1),
    cox_algo_uw = extract_cox_robust(cox_al_com)$uw_al,
    cox_pmr_uw  = extract_cox_robust(cox_pmr_com)$uw_pmr
  ),
  withdrawal_era_wilcox = list(
    pre_n = length(wd_pre),
    post_n = length(wd_post),
    hl_diff_yr = round(as.numeric(wt_wd$estimate), 2),
    p = round(as.numeric(wt_wd$p.value), 6)
  ),
  esmo_mcbs_summary = list(
    n_total = nrow(esmo),
    n_glm_nonzero = nrow(esmo_glm_df),
    n_non_form3 = nrow(esmo_nonf3),
    n_solid = nrow(esmo_sol),
    aa_n = sum(esmo$is_aa == 1),
    aa_scb_pct = round(mean(esmo$scb[esmo$is_aa == 1]) * 100, 2),
    regular_n = sum(esmo$is_aa == 0),
    regular_scb_pct = round(mean(esmo$scb[esmo$is_aa == 0]) * 100, 2),
    fisher_aa_vs_reg_p = round(as.numeric(fisher.test(table(esmo$is_aa, esmo$scb))$p.value), 6),
    fisher_by_state = fisher_by_state,
    non_form3_by_state = non_form3_by_state,
    glm_aa_vs_reg_clustered = extract_glm(ct_bin),
    glm_by_state_clustered  = extract_glm(ct_grp),
    glm_by_state_form3_adj  = extract_glm(ct_grp_adj),
    glm_non_form3_aa_vs_reg = extract_glm(ct_nonf3),
    glm_non_form3_by_state  = extract_glm(ct_nonf3_grp),
    glm_solid_only_clustered = extract_glm(ct_sol)
  )
)

write_json(out, file.path(res_dir, "r_p13_exact_stats.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)

si <- capture.output(sessionInfo())
writeLines(si, file.path(res_dir, "r_session_info.txt"))
writeLines(si, file.path(ver_dir, "r_session_info.txt"))

cat(sprintf("R 4.5.3 final DONE: N=%d AA | Primary n=202 Analytic FG Underway->Conv sHR=%.3f (P=%.4g), Wd sHR=%.3f (P=%.4g), Wd Cox HR=%.3f (P=%.4g) | Common-cutoff EMA=%.2f vs PMDA=%.2f (KM114 %.2f vs %.2f, Cox HR=%.2f) | ESMO N=%d (AA=%.1f%% vs Reg=%.1f%%)\n",
    nrow(aa),
    out$fine_gray_202_any_conversion$underway_at_aa$shr, out$fine_gray_202_any_conversion$underway_at_aa$p,
    out$fine_gray_202_withdrawal$underway_at_aa$shr, out$fine_gray_202_withdrawal$underway_at_aa$p,
    out$cox_202_withdrawal$uw$hr, out$cox_202_withdrawal$uw$p_robust,
    out$transcontinental_lags$common_cutoff_ema_median_mo, out$transcontinental_lags$common_cutoff_pmda_median_mo,
    out$transcontinental_lags$common_cutoff_km114_ema_median_mo, out$transcontinental_lags$common_cutoff_km114_pmda_median_mo,
    out$transcontinental_lags$common_cutoff_20260219_cox_hr,
    nrow(esmo), out$esmo_mcbs_summary$aa_scb_pct, out$esmo_mcbs_summary$regular_scb_pct))
