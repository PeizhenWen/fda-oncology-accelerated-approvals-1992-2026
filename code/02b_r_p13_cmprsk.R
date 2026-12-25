#!/usr/bin/env Rscript
# Article 59 (P13) — Final Independent R 4.5.3 Cross-Verification Engine
# Runs independent cmprsk::cuminc, cmprsk::crr (Fine-Gray sHR + drug-level cluster
# bootstrap 95% CIs, B = 500), drug-clustered survival::coxph (cause-specific HR),
# right-censored KM completion time (survival::survfit), sandwich::vcovCL drug-clustered
# logistic regression, exact Cohen's kappa / Gwet's AC1, and harmonized transcontinental
# Wilcoxon / Hodges-Lehmann / paired Cox approval-lag inference (signed lags preserved!).

suppressPackageStartupMessages({
  library(cmprsk)
  library(survival)
  library(sandwich)
  library(lmtest)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
base_dir <- if (length(args) >= 1) args[1] else normalizePath(file.path(script_dir, ".."))
res_dir  <- file.path(base_dir, "results")
ver_dir  <- file.path(base_dir, "environment")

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

# 2. Underway-at-AA Stratified Aalen-Johansen CIF + Gray's Test
ct_sub <- aa[!is.na(aa$underway_at_aa) & aa$underway_at_aa != "", ]
ct_sub$uw <- as.integer(ct_sub$underway_at_aa)
ct_sub$uw_lbl <- ifelse(ct_sub$uw == 1, "Underway-at-AA", "Post-AA Initiated")
ct_sub$cr_any <- ifelse(ct_sub$cr_state %in% c(1, 2), 1L, ifelse(ct_sub$cr_state == 3, 2L, 0L))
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

# 3. Multivariable Fine-Gray Competing-Risks Regression (with Drug-Clustered Bootstrap SEs, B = 500)
#    + Drug-Clustered Cause-Specific Cox
ct_sub$is_solid   <- as.integer(ct_sub$malignancy_class == "Solid Tumor")
ct_sub$is_sa_piv  <- as.integer(ct_sub$pivotal_randomized == 0)
ct_sub$is_bm      <- as.integer(ct_sub$biomarker_selected)
ct_sub$is_post_fd <- as.integer(ct_sub$era_code == 2)
ct_sub$is_bt      <- as.integer(ct_sub$era_code == 1)

make_X_fg <- function(df_in) {
  cbind(
    underway_at_aa     = df_in$uw,
    solid_vs_heme      = df_in$is_solid,
    single_arm_pivotal = df_in$is_sa_piv,
    biomarker_selected = df_in$is_bm,
    breakthrough_era   = df_in$is_bt,
    post_fdora_era     = df_in$is_post_fd
  )
}

fit_crr_clustered <- function(df_in, status_col, failcode, B = 500, seed = 20261225) {
  X0 <- make_X_fg(df_in)
  fit0 <- crr(ftime = df_in$fu_years, fstatus = df_in[[status_col]], cov1 = X0, failcode = failcode, cencode = 0)
  b0 <- fit0$coef
  se_naive <- sqrt(diag(fit0$var))
  # Drug-level cluster bootstrap
  set.seed(seed)
  drugs <- unique(df_in$inn)
  idx_by_drug <- split(seq_len(nrow(df_in)), df_in$inn)
  boot_mat <- matrix(NA_real_, nrow = B, ncol = length(b0))
  colnames(boot_mat) <- names(b0)
  for (b_i in seq_len(B)) {
    sampled_drugs <- sample(drugs, size = length(drugs), replace = TRUE)
    row_idx <- unlist(idx_by_drug[sampled_drugs], use.names = FALSE)
    db <- df_in[row_idx, , drop = FALSE]
    fb <- tryCatch(
      crr(ftime = db$fu_years, fstatus = db[[status_col]], cov1 = make_X_fg(db), failcode = failcode, cencode = 0),
      error = function(e) NULL
    )
    if (!is.null(fb) && isTRUE(fb$converged) && all(is.finite(fb$coef)) && max(abs(fb$coef)) < 15) {
      boot_mat[b_i, ] <- fb$coef
    }
  }
  valid_b <- complete.cases(boot_mat)
  n_valid <- sum(valid_b)
  se_boot <- apply(boot_mat[valid_b, , drop = FALSE], 2, sd)
  out <- list()
  for (j in seq_along(b0)) {
    rn <- names(b0)[j]
    bj <- as.numeric(b0[j])
    seb <- as.numeric(se_boot[j])
    sen <- as.numeric(se_naive[j])
    p_boot <- 2 * pnorm(-abs(bj / seb))
    p_naive <- 2 * pnorm(-abs(bj / sen))
    out[[rn]] <- list(
      shr = round(exp(bj), 6),
      ci_low = round(exp(bj - 1.96 * seb), 6),
      ci_high = round(exp(bj + 1.96 * seb), 6),
      p = round(p_boot, 6),
      ci_low_naive = round(exp(bj - 1.96 * sen), 6),
      ci_high_naive = round(exp(bj + 1.96 * sen), 6),
      p_naive = round(p_naive, 6),
      boot_converged = n_valid
    )
  }
  return(out)
}

fg_any_conv <- fit_crr_clustered(ct_sub, "cr_any", failcode = 1, B = 500, seed = 20261225)
fg_os_conv  <- fit_crr_clustered(ct_sub, "cr_state", failcode = 1, B = 500, seed = 20261226)
fg_withdrawn <- fit_crr_clustered(ct_sub, "cr_any", failcode = 2, B = 500, seed = 20261227)

extract_cox <- function(fit) {
  s <- summary(fit)$coefficients
  out <- list()
  for (rn in rownames(s)) {
    b <- s[rn, "coef"]
    rse <- s[rn, "robust se"]
    out[[rn]] <- list(
      hr = round(exp(b), 6),
      ci_low = round(exp(b - 1.96 * rse), 6),
      ci_high = round(exp(b + 1.96 * rse), 6),
      p_robust = round(s[rn, "Pr(>|z|)"], 6)
    )
  }
  return(out)
}
cox_any <- coxph(Surv(fu_years, cr_any == 1) ~ uw + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = ct_sub, cluster = inn)
cox_os  <- coxph(Surv(fu_years, cr_state == 1) ~ uw + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = ct_sub, cluster = inn)
cox_wd  <- coxph(Surv(fu_years, cr_any == 2) ~ uw + is_solid + is_sa_piv + is_bm + is_bt + is_post_fd, data = ct_sub, cluster = inn)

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

# Non-breast sensitivity
ct_nb <- ct_sub[ct_sub$is_breast_only == 0, ]
fg_nb_conv <- fit_crr_clustered(ct_nb, "cr_any", failcode = 1, B = 200, seed = 20261228)

# 3b. Right-Censored KM Time to Actual Confirmatory Primary Completion (Dec 14, 2026 cutoff!)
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

# 4. Dual-Engine OS-vs-Surrogate Concordance (Primary Indication Adjudication vs Automated Check)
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

# 5. Pre-vs-Post FDORA Day-0 Underway-at-AA Fisher Exact Tests
m_uw <- matrix(c(
  sum(ct_sub$uw[ct_sub$era_code == 2] == 1),
  sum(ct_sub$uw[ct_sub$era_code == 2] == 0),
  sum(ct_sub$uw[ct_sub$era_code < 2] == 1),
  sum(ct_sub$uw[ct_sub$era_code < 2] == 0)
), nrow = 2, byrow = TRUE)
ft_uw <- fisher.test(m_uw)

m_uw_bt <- matrix(c(
  sum(ct_sub$uw[ct_sub$era_code == 2] == 1),
  sum(ct_sub$uw[ct_sub$era_code == 2] == 0),
  sum(ct_sub$uw[ct_sub$era_code == 1] == 1),
  sum(ct_sub$uw[ct_sub$era_code == 1] == 0)
), nrow = 2, byrow = TRUE)
ft_uw_bt <- fisher.test(m_uw_bt)

# 6. Transcontinental EMA & PMDA Approval Lags (Harmonized Cutoffs + Signed Lags Preserved!)
ema_lags <- as.numeric(drg$ema_lag_from_orig_mo)
ema_lags <- ema_lags[!is.na(ema_lags)]
wt_ema <- wilcox.test(ema_lags, mu = 0, conf.int = TRUE)
n_ema_pre_fda <- sum(ema_lags < 0)

drg_pw <- drg[drg$in_pmda_archive_window == 1, ]
pmda_lags <- as.numeric(drg_pw$pmda_lag_from_orig_mo)
pmda_lags <- pmda_lags[!is.na(pmda_lags)]
wt_pmda <- wilcox.test(pmda_lags, mu = 0, conf.int = TRUE)
n_pmda_pre_fda <- sum(pmda_lags < 0)

# Paired PMDA vs EMA lag among drugs approved in both EU & Japan within PMDA window
both <- drg_pw[!is.na(as.numeric(drg_pw$ema_lag_from_orig_mo)) & !is.na(as.numeric(drg_pw$pmda_lag_from_orig_mo)), ]
wt_pair <- wilcox.test(as.numeric(both$pmda_lag_from_orig_mo), as.numeric(both$ema_lag_from_orig_mo), paired = TRUE, conf.int = TRUE)

# Paired drug-clustered Cox: harmonized agency cutoffs (EMA 2026-12-09; PMDA 2026-02-19)
# STRICT risk-set eligibility: exclude drugs already approved in EU or Japan prior to US FDA approval (NO 0.05-mo clamping!)
ema_cutoff  <- as.Date("2026-12-09")
pmda_cutoff <- as.Date("2026-02-19")
orig_dt <- as.Date(drg_pw$fda_orig_date)
ema_dt  <- as.Date(ifelse(drg_pw$ema_auth_date == "", NA, drg_pw$ema_auth_date))
pmda_dt <- as.Date(ifelse(drg_pw$pmda_date == "", NA, drg_pw$pmda_date))
ema_ev  <- ifelse(!is.na(ema_dt) & grepl("^(Authorised|Withdrawn / Lapsed)", drg_pw$ema_status), 1L, 0L)
pmda_ev <- as.integer(drg_pw$pmda_approved)
ema_t_raw  <- as.numeric(ifelse(ema_ev == 1, ema_dt - orig_dt, ema_cutoff - orig_dt)) / 30.4375
pmda_t_raw <- as.numeric(ifelse(pmda_ev == 1, pmda_dt - orig_dt, pmda_cutoff - orig_dt)) / 30.4375

# Keep strictly FDA-first drugs (both EMA and PMDA event/censor times > 0) for time-to-subsequent-authorization Cox!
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

# 7. ESMO-MCBS Clinical Value Drug-Clustered Logistic Regression (Strict 1-to-1 Linked Cohort!)
esmo$is_aa_num <- as.integer(esmo$is_aa)
esmo$is_heme   <- as.integer(esmo$esmo_domain == "Hematologic")
esmo$is_sa     <- as.integer(esmo$is_single_arm)
# Handle complete separation cleanly (exclude 0-SCB groups from MLE GLM and evaluate via exact Fisher test!)
esmo_nonzero_grps <- names(which(tapply(esmo$scb, esmo$pathway_group, sum) > 0))
esmo_glm_df <- esmo[esmo$pathway_group %in% esmo_nonzero_grps, ]
lvls <- intersect(c("Regular Approval Benchmark", "Converted (OS-Verified)", "Converted (Surrogate-Only)", "Ongoing", "Withdrawn"), esmo_nonzero_grps)
esmo_glm_df$grp_f <- factor(esmo_glm_df$pathway_group, levels = lvls)

glm_esmo_bin <- glm(scb ~ is_aa_num + is_heme + is_sa, data = esmo, family = binomial())
vc_bin <- vcovCL(glm_esmo_bin, cluster = esmo$inn)
ct_bin <- coeftest(glm_esmo_bin, vcov = vc_bin)

glm_esmo_grp <- glm(scb ~ grp_f + is_heme, data = esmo_glm_df, family = binomial())
vc_grp <- vcovCL(glm_esmo_grp, cluster = esmo_glm_df$inn)
ct_grp <- coeftest(glm_esmo_grp, vcov = vc_grp)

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

# Exact Fisher tests for each AA state vs Regular Approval Benchmark (handles 0% SCB cleanly!)
reg_scb <- sum(esmo$scb[esmo$pathway_group == "Regular Approval Benchmark"])
reg_n   <- sum(esmo$pathway_group == "Regular Approval Benchmark")
fisher_by_state <- list()
for (st_nm in c("Converted (OS-Verified)", "Converted (Surrogate-Only)", "Ongoing", "Withdrawn")) {
  sub_g <- esmo[esmo$pathway_group == st_nm, ]
  if (nrow(sub_g) > 0) {
    k_g <- sum(sub_g$scb); n_g <- nrow(sub_g)
    ft <- fisher.test(matrix(c(k_g, n_g - k_g, reg_scb, reg_n - reg_scb), nrow = 2, byrow = TRUE))
    fisher_by_state[[st_nm]] <- list(
      k = k_g, n = n_g, pct = round(k_g / n_g * 100, 1),
      or = round(as.numeric(ft$estimate), 3),
      p = round(as.numeric(ft$p.value), 6)
    )
  }
}

esmo_sol <- esmo[esmo$esmo_domain == "Solid", ]
glm_sol <- glm(scb ~ is_aa_num + is_sa, data = esmo_sol, family = binomial())
ct_sol  <- coeftest(glm_sol, vcov = vcovCL(glm_sol, cluster = esmo_sol$inn))

# Withdrawal exposure Pre- vs Post-FDORA Wilcoxon
wd_pre  <- wd$fu_years[grepl("^Pre-FDORA", wd$wd_era)]
wd_post <- wd$fu_years[grepl("^Post-FDORA", wd$wd_era)]
wt_wd <- wilcox.test(wd_post, wd_pre, conf.int = TRUE)

out <- list(
  r_version = R.version.string,
  n_aa = nrow(aa),
  n_ctgov_linked = nrow(ct_sub),
  cif_overall_3yr  = cif_overall_3yr,
  cif_overall_5yr  = cif_overall_5yr,
  cif_overall_10yr = cif_overall_10yr,
  cif_underway_5yr = cif_underway_5yr,
  fine_gray_any_conversion = fg_any_conv,
  fine_gray_os_conversion  = fg_os_conv,
  fine_gray_withdrawal     = fg_withdrawn,
  fine_gray_non_breast_conv = fg_nb_conv,
  cox_clustered_any_conv   = extract_cox(cox_any),
  cox_clustered_os_conv    = extract_cox(cox_os),
  cox_clustered_withdrawal = extract_cox(cox_wd),
  cox_clustered_any_conv_pure_algo_sensitivity = extract_cox(cox_any_algo),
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
    paired_both_n = nrow(both),
    paired_pmda_minus_ema_hl_mo = round(as.numeric(wt_pair$estimate), 2),
    paired_pmda_minus_ema_p = round(as.numeric(wt_pair$p.value), 6),
    paired_cox_fda_first_n = as.integer(sum(fda_first_mask)),
    paired_cox_excl_pre_fda_n = as.integer(n_excl_pre_fda_cox),
    paired_cox_pmda_vs_ema_hr = round(exp(b_r), 6),
    paired_cox_pmda_vs_ema_ci = c(round(exp(b_r - 1.96 * se_r), 6), round(exp(b_r + 1.96 * se_r), 6)),
    paired_cox_pmda_vs_ema_p  = round(as.numeric(sr_reg[1, "Pr(>|z|)"]), 6)
  ),
  withdrawal_era_wilcox = list(
    pre_n = length(wd_pre),
    post_n = length(wd_post),
    hl_diff_yr = round(as.numeric(wt_wd$estimate), 2),
    p = round(as.numeric(wt_wd$p.value), 6)
  ),
  esmo_mcbs_summary = list(
    n_total = nrow(esmo),
    aa_n = sum(esmo$is_aa == 1),
    aa_scb_pct = round(mean(esmo$scb[esmo$is_aa == 1]) * 100, 2),
    regular_n = sum(esmo$is_aa == 0),
    regular_scb_pct = round(mean(esmo$scb[esmo$is_aa == 0]) * 100, 2),
    fisher_aa_vs_reg_p = round(as.numeric(fisher.test(table(esmo$is_aa, esmo$scb))$p.value), 6),
    fisher_by_state = fisher_by_state,
    glm_aa_vs_reg_clustered = extract_glm(ct_bin),
    glm_by_state_clustered  = extract_glm(ct_grp),
    glm_solid_only_clustered = extract_glm(ct_sol)
  )
)

write_json(out, file.path(res_dir, "r_p13_exact_stats.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)

si <- capture.output(sessionInfo())
writeLines(si, file.path(res_dir, "r_session_info.txt"))
writeLines(si, file.path(ver_dir, "r_session_info.txt"))

cat(sprintf("R 4.5.3 DONE: N=%d AA | CIF5 OS=%.2f%% Surr=%.2f%% Wd=%.2f%% | FG Underway->Conv sHR=%.3f (boot P=%.4g) | Cox Any HR=%.3f (P=%.4g) | KM pcomp med=%.2f yr | ESMO AA=%.1f%% vs Reg=%.1f%%\n",
    nrow(aa), cif_overall_5yr$os_conv, cif_overall_5yr$surr_conv, cif_overall_5yr$withdrawn,
    out$fine_gray_any_conversion$underway_at_aa$shr, out$fine_gray_any_conversion$underway_at_aa$p,
    out$cox_clustered_any_conv$uw$hr, out$cox_clustered_any_conv$uw$p_robust,
    km_pcomp_summary$median_yr,
    out$esmo_mcbs_summary$aa_scb_pct, out$esmo_mcbs_summary$regular_scb_pct))
