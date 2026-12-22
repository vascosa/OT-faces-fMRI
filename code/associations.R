# ==============================================================================
# SETUP AND DATA LOADING
# ==============================================================================
library(readr)
library(dplyr)
library(Rfit)
library(tibble)
library(tidyr)


args      <- commandArgs(trailingOnly = TRUE)
out_dir   <- if (length(args) >= 1) args[1] else "../associations/with_outliers"
data_file <- if (length(args) >= 2) args[2] else "../participant_data.csv"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Load Data (one row per participant; Group 1 = PBO, 2 = OT, 3 = HC)
dat <- read_csv(data_file, show_col_types = FALSE)
G1 <- filter(dat, Group == 1)
G2 <- filter(dat, Group == 2)
G3 <- filter(dat, Group == 3)

# 2. Define Variable Lists
# Clusters with significant PBO-OT and PBO-HC pairwise effects in the corrected
# post hoc model (Table 2, raw age and meanFD). 
connectivity_vars <- c(
  "Happy_CMAL","Happy_SFAL","Happy_AmygdalaL","Fearful_LBAL_574239",
  "Fearful_SFAL_542139","Fearful_SFAL_397509",
  "FearfulNeutral_LBAR_Fearful",
  "Happy_LBAR","Fearful_AmygdalaL",
  "Fearful_SFAL_241260","Fearful_SFAL_336018",
  "Fearful_SFAL_483627","Happy_CMAR")

# List of variables that exist in ALL 3 groups
vars_3group <- c("EQemotionalreact","OT_PK0","EQcognitiveemp","testosterona","cortisol")

# List of variables that exist ONLY in G1 and G2
vars_2group <- c("CPZequivdayTOTAL","Disease_duration",
                 "PANSSpositive","PANSSnegative","PANSSgeneral",
                 "BNSSmotivational","BNSSexpressive")

all_clinical_vars <- c(vars_2group, vars_3group)

# 3. Merge and Pre-process
df_G1G2   <- bind_rows(G1, G2)
df_G1G2G3 <- bind_rows(G1, G2, G3)

df_G1G2$Group   <- as.factor(df_G1G2$Group)
df_G1G2G3$Group <- as.factor(df_G1G2G3$Group)

g_levels <- levels(df_G1G2G3$Group)  # e.g. "1","2","3"

std_covs <- function(d) {
  d %>% mutate(
    Age_centered     = scale(Age,     center = TRUE, scale = TRUE)[,1],
    mean_fd_centered = scale(meanFD, center = TRUE, scale = TRUE)[,1]
  )
}
df_G1G2   <- std_covs(df_G1G2)
df_G1G2G3 <- std_covs(df_G1G2G3)

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

# Effect-size r from F (or t²) statistic and residual df
calc_r <- function(stat, df, estimate = 1) {
  if (abs(stat) < 1e-9) return(0)
  r_val <- sqrt(stat / (stat + df))
  if (estimate < 0) r_val <- -r_val
  return(r_val)
}

# BKY (2006) two-stage FDR correction
p.adjust.BKY06 <- function(p, alpha = 0.05) {
  p_clean <- p[!is.na(p)]
  m <- length(p_clean)
  if (m == 0) return(p)
  alpha_prime <- alpha / (1 + alpha)
  p_bh  <- p.adjust(p_clean, method = "BH")
  r1    <- sum(p_bh <= alpha_prime)
  m0_est <- if (r1 == 0) m else if (r1 == m) 0 else m - r1
  pi0   <- if (m0_est == 0) 1/m else m0_est / m
  p_bky <- p_bh * pi0
  ord   <- order(p_clean)
  p_bky_cummin <- rev(cummin(rev(p_bky[ord])))
  p_final_clean <- numeric(m)
  p_final_clean[ord] <- p_bky_cummin
  p_final_clean <- pmin(p_final_clean, 1)
  p_out <- rep(NA, length(p))
  p_out[!is.na(p)] <- p_final_clean
  return(p_out)
}

# Safe drop.test: returns NULL (not an error) on failure.
# Captures the collinearity warnings that accompany the known failure mode so
# they don't pollute the console; the caller decides what to log.
safe_drop_test <- function(fit_full, fit_reduced) {
  tryCatch(
    withCallingHandlers(
      drop.test(fit_full, fit_reduced),
      warning = function(w) {
        if (grepl("collinear", conditionMessage(w), ignore.case = TRUE))
          invokeRestart("muffleWarning")
      }
    ),
    error = function(e) NULL
  )
}

# Safe summary.rfit: returns NULL if chol() fails on a rank-deficient design matrix.
# This happens when rfit() itself succeeds but the Gram matrix is singular, which
# prevents computation of standard errors needed for t-values and p-values.
safe_summary_coef <- function(fit) {
  tryCatch(
    withCallingHandlers(
      summary(fit)$coefficients,
      warning = function(w) {
        if (grepl("collinear", conditionMessage(w), ignore.case = TRUE))
          invokeRestart("muffleWarning")
      }
    ),
    error = function(e) NULL
  )
}

# Extract interaction term p/r/t from a coefficient table
get_int_term <- function(model_sum, grp_term, var_term, df_res) {
  pat <- paste0(grp_term, ".*:", var_term, "|", var_term, ":.*", grp_term)
  idx <- grep(pat, rownames(model_sum))
  if (length(idx) > 0) {
    est   <- model_sum[idx, "Estimate"]
    t_val <- model_sum[idx, "t.value"]
    p_val <- model_sum[idx, "p.value"]
    list(p = p_val, r = calc_r(t_val^2, df_res, est), t = t_val)
  } else {
    list(p = NA, r = NA, t = NA)
  }
}

# ==============================================================================
# INITIALIZE RESULT STORAGE
# ==============================================================================
res <- list(
  main   = list(p = list(), r = list(), stat = list(), df1 = list(), df2 = list()),
  int_gl = list(p = list(), r = list(), stat = list(), df1 = list(), df2 = list()),
  s_g1   = list(p = list(), r = list(), stat = list(), df2 = list()),
  s_g2   = list(p = list(), r = list(), stat = list(), df2 = list()),
  s_g3   = list(p = list(), r = list(), stat = list(), df2 = list()),
  pw_12  = list(p = list(), r = list(), stat = list(), df2 = list()),
  pw_13  = list(p = list(), r = list(), stat = list(), df2 = list()),
  pw_23  = list(p = list(), r = list(), stat = list(), df2 = list())
)

for (metric in names(res)) {
  for (act in connectivity_vars) {
    res[[metric]]$p[[act]]    <- setNames(rep(NA_real_, length(all_clinical_vars)), all_clinical_vars)
    res[[metric]]$r[[act]]    <- setNames(rep(NA_real_, length(all_clinical_vars)), all_clinical_vars)
    res[[metric]]$stat[[act]] <- setNames(rep(NA_real_, length(all_clinical_vars)), all_clinical_vars)
    res[[metric]]$df2[[act]]  <- setNames(rep(NA_real_, length(all_clinical_vars)), all_clinical_vars)
    if ("df1" %in% names(res[[metric]]))
      res[[metric]]$df1[[act]] <- setNames(rep(NA_real_, length(all_clinical_vars)), all_clinical_vars)
  }
}


# ==============================================================================
# MAIN ANALYSIS LOOP
# ==============================================================================

for (activation in connectivity_vars) {
  message("Processing: ", activation)

  for (clinical_var in all_clinical_vars) {

    # ------------------------------------------------------------------
    # 1. Dataset selection
    # ------------------------------------------------------------------
    is_3group <- clinical_var %in% vars_3group
    curr_df   <- if (is_3group) df_G1G2G3 else df_G1G2

    # ------------------------------------------------------------------
    # 2. Subset & clean
    # ------------------------------------------------------------------
    df_loop <- curr_df %>%
      select(all_of(c(activation, "Group", "Age_centered", "mean_fd_centered", clinical_var))) %>%
      drop_na()

    min_rows <- length(unique(df_loop$Group)) * 3 + 5
    if (nrow(df_loop) < min_rows) {
      log_failure(activation, clinical_var, "ALL (insufficient data)")
      next
    }

    # Mean-center clinical variable (do NOT scale — keeps interpretation)
    df_loop[[clinical_var]] <- scale(df_loop[[clinical_var]], center = TRUE, scale = FALSE)[,1]

    # ------------------------------------------------------------------
    # 3. Fit the three nested models independently
    # ------------------------------------------------------------------
    f_full <- as.formula(paste(activation, "~ Group *", clinical_var, "+ Age_centered + mean_fd_centered"))
    f_main <- as.formula(paste(activation, "~ Group +", clinical_var, "+ Age_centered + mean_fd_centered"))
    f_null <- as.formula(paste(activation, "~ Group + Age_centered + mean_fd_centered"))

    fit_full <- tryCatch(rfit(f_full, data = df_loop), error = function(e) NULL)
    fit_main <- tryCatch(rfit(f_main, data = df_loop), error = function(e) NULL)
    fit_null <- tryCatch(rfit(f_null, data = df_loop), error = function(e) NULL)

    # Residual df
    df_full <- if (!is.null(fit_full)) length(fit_full$y) - length(fit_full$coefficients) else NA
    df_main <- if (!is.null(fit_main)) length(fit_main$y) - length(fit_main$coefficients) else NA

    # ------------------------------------------------------------------
    # 4. MAIN EFFECT
    # ------------------------------------------------------------------
    if (!is.null(fit_main) && !is.null(fit_null)) {

      test_main <- safe_drop_test(fit_main, fit_null)

      if (!is.null(test_main)) {
        coef_tbl <- safe_summary_coef(fit_main)
        if (!is.null(coef_tbl) && clinical_var %in% rownames(coef_tbl)) {
          est_main <- coef_tbl[clinical_var, "Estimate"]
          res$main$p[[activation]][clinical_var]    <- test_main$p.value
          res$main$r[[activation]][clinical_var]    <- calc_r(test_main$F, df_main, est_main)
          res$main$stat[[activation]][clinical_var] <- test_main$F
          res$main$df1[[activation]][clinical_var]  <- 1
          res$main$df2[[activation]][clinical_var]  <- df_main
        } else if (is.null(coef_tbl)) {
          # drop.test p-value is still valid; only r needs the estimate from summary
          res$main$p[[activation]][clinical_var]    <- test_main$p.value
          res$main$stat[[activation]][clinical_var] <- test_main$F
          res$main$df1[[activation]][clinical_var]  <- 1
          res$main$df2[[activation]][clinical_var]  <- df_main
          log_failure(activation, clinical_var, "main (p saved, r NA: summary.rfit chol failed)")
        }
      } else {
        log_failure(activation, clinical_var, "main")
      }

    } else {
      log_failure(activation, clinical_var, "main (rfit failed)")
    }

    # ------------------------------------------------------------------
    # 5. INTERACTION + SIMPLE SLOPES + PAIRWISE
    # ------------------------------------------------------------------
    if (is.null(fit_full)) {
      log_failure(activation, clinical_var, "interaction+slopes+pairwise (fit_full failed)")
      next
    }

    # 5a. Global interaction test (fit_full vs fit_main)
    if (!is.null(fit_main)) {
      test_int <- safe_drop_test(fit_full, fit_main)
      if (!is.null(test_int)) {
        int_df1 <- if (is_3group) 2L else 1L
        res$int_gl$p[[activation]][clinical_var]    <- test_int$p.value
        res$int_gl$r[[activation]][clinical_var]    <- calc_r(test_int$F, df_full, 1)
        res$int_gl$stat[[activation]][clinical_var] <- test_int$F
        res$int_gl$df1[[activation]][clinical_var]  <- int_df1
        res$int_gl$df2[[activation]][clinical_var]  <- df_full
      } else {
        log_failure(activation, clinical_var, "interaction+slopes+pairwise (drop.test failed)")
        # Still attempt simple slopes below — they come from rfit summaries, not drop.test
      }
    }

    # 5b. Simple slopes & pairwise contrasts via re-leveling
    #     Group 1 as reference
    df_loop$G_ref1 <- relevel(df_loop$Group, ref = g_levels[1])
    fit_g1 <- tryCatch(
      rfit(as.formula(paste(activation, "~ G_ref1 *", clinical_var, "+ Age_centered + mean_fd_centered")),
           data = df_loop),
      error = function(e) NULL)
    sum_g1 <- if (!is.null(fit_g1)) safe_summary_coef(fit_g1) else NULL
    if (!is.null(fit_g1) && is.null(sum_g1))
      log_failure(activation, clinical_var, "slopes+pairwise G1 (summary.rfit chol failed)")

    #     Group 2 as reference
    df_loop$G_ref2 <- relevel(df_loop$Group, ref = g_levels[2])
    fit_g2 <- tryCatch(
      rfit(as.formula(paste(activation, "~ G_ref2 *", clinical_var, "+ Age_centered + mean_fd_centered")),
           data = df_loop),
      error = function(e) NULL)
    sum_g2 <- if (!is.null(fit_g2)) safe_summary_coef(fit_g2) else NULL
    if (!is.null(fit_g2) && is.null(sum_g2))
      log_failure(activation, clinical_var, "slopes+pairwise G2 (summary.rfit chol failed)")

    #     Group 3 as reference (only when 3-group)
    sum_g3 <- NULL
    if (is_3group) {
      df_loop$G_ref3 <- relevel(df_loop$Group, ref = g_levels[3])
      fit_g3 <- tryCatch(
        rfit(as.formula(paste(activation, "~ G_ref3 *", clinical_var, "+ Age_centered + mean_fd_centered")),
             data = df_loop),
        error = function(e) NULL)
      sum_g3 <- if (!is.null(fit_g3)) safe_summary_coef(fit_g3) else NULL
      if (!is.null(fit_g3) && is.null(sum_g3))
        log_failure(activation, clinical_var, "slopes+pairwise G3 (summary.rfit chol failed)")
    }

    # Simple slope G1
    if (!is.null(sum_g1) && clinical_var %in% rownames(sum_g1)) {
      res$s_g1$p[[activation]][clinical_var]    <- sum_g1[clinical_var, "p.value"]
      res$s_g1$r[[activation]][clinical_var]    <- calc_r(sum_g1[clinical_var, "t.value"]^2, df_full, sum_g1[clinical_var, "Estimate"])
      res$s_g1$stat[[activation]][clinical_var] <- sum_g1[clinical_var, "t.value"]
      res$s_g1$df2[[activation]][clinical_var]  <- df_full
    }

    # Simple slope G2
    if (!is.null(sum_g2) && clinical_var %in% rownames(sum_g2)) {
      res$s_g2$p[[activation]][clinical_var]    <- sum_g2[clinical_var, "p.value"]
      res$s_g2$r[[activation]][clinical_var]    <- calc_r(sum_g2[clinical_var, "t.value"]^2, df_full, sum_g2[clinical_var, "Estimate"])
      res$s_g2$stat[[activation]][clinical_var] <- sum_g2[clinical_var, "t.value"]
      res$s_g2$df2[[activation]][clinical_var]  <- df_full
    }

    # Simple slope G3
    if (is_3group && !is.null(sum_g3) && clinical_var %in% rownames(sum_g3)) {
      res$s_g3$p[[activation]][clinical_var]    <- sum_g3[clinical_var, "p.value"]
      res$s_g3$r[[activation]][clinical_var]    <- calc_r(sum_g3[clinical_var, "t.value"]^2, df_full, sum_g3[clinical_var, "Estimate"])
      res$s_g3$stat[[activation]][clinical_var] <- sum_g3[clinical_var, "t.value"]
      res$s_g3$df2[[activation]][clinical_var]  <- df_full
    }

    # Pairwise: G1 vs G2 (interaction term in fit_g1)
    if (!is.null(sum_g1)) {
      pw12 <- get_int_term(sum_g1, paste0("G_ref1", g_levels[2]), clinical_var, df_full)
      res$pw_12$p[[activation]][clinical_var]    <- pw12$p
      res$pw_12$r[[activation]][clinical_var]    <- pw12$r
      res$pw_12$stat[[activation]][clinical_var] <- pw12$t
      res$pw_12$df2[[activation]][clinical_var]  <- df_full
    }

    if (is_3group) {
      # Pairwise: G1 vs G3 (interaction term in fit_g1)
      if (!is.null(sum_g1)) {
        pw13 <- get_int_term(sum_g1, paste0("G_ref1", g_levels[3]), clinical_var, df_full)
        res$pw_13$p[[activation]][clinical_var]    <- pw13$p
        res$pw_13$r[[activation]][clinical_var]    <- pw13$r
        res$pw_13$stat[[activation]][clinical_var] <- pw13$t
        res$pw_13$df2[[activation]][clinical_var]  <- df_full
      }
      # Pairwise: G2 vs G3 (interaction term in fit_g2)
      if (!is.null(sum_g2)) {
        pw23 <- get_int_term(sum_g2, paste0("G_ref2", g_levels[3]), clinical_var, df_full)
        res$pw_23$p[[activation]][clinical_var]    <- pw23$p
        res$pw_23$r[[activation]][clinical_var]    <- pw23$r
        res$pw_23$stat[[activation]][clinical_var] <- pw23$t
        res$pw_23$df2[[activation]][clinical_var]  <- df_full
      }
    }

  }  # end clinical_var loop
}  # end activation loop

# ==============================================================================
# CORRECTION AND EXPORT
# ==============================================================================

save_matrix <- function(data_list, filename_suffix) {
  df_out <- as.data.frame(data_list)
  df_out <- tibble(clinical_var = rownames(df_out), df_out)
  write_csv(df_out, file.path(out_dir, paste0(filename_suffix, ".csv")))
}

name_map <- list(
  main   = "MainEffect",
  int_gl = "Interaction_Global",
  s_g1   = "SimpleSlope_G1",
  s_g2   = "SimpleSlope_G2",
  s_g3   = "SimpleSlope_G3",
  pw_12  = "Pairwise_G1vsG2",
  pw_13  = "Pairwise_G1vsG3",
  pw_23  = "Pairwise_G2vsG3"
)

for (key in names(res)) {
  raw_p_list <- res[[key]]$p
  raw_r_list <- res[[key]]$r

  adj_p_list <- lapply(connectivity_vars, function(act) {
    p.adjust.BKY06(raw_p_list[[act]], alpha = 0.05)
  })
  names(adj_p_list) <- connectivity_vars

  base_name <- name_map[[key]]
  save_matrix(raw_p_list, paste0(base_name, "_pvals_RAW"))
  save_matrix(adj_p_list, paste0(base_name, "_pvals_FDR_BKY"))
  save_matrix(raw_r_list, paste0(base_name, "_rvals"))

  # stat: F for main/int_gl, t for slopes/pairwise
  save_matrix(res[[key]]$stat, paste0(base_name, "_statvals"))
  save_matrix(res[[key]]$df2,  paste0(base_name, "_dof"))
  if ("df1" %in% names(res[[key]]))
    save_matrix(res[[key]]$df1, paste0(base_name, "_df1"))
}


message(strrep("=", 70))
message("Analysis complete. 24 CSV files generated.")
