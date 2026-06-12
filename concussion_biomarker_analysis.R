# =============================================================================
# Serum Biomarkers and Concussion History in Older Adults — Analysis Script
# Snowden-Richardson et al., BRAIN Communications
#
# Data file: Aim1_R.xlsx (Sheet2)
# Outcome variables (binary, 0/1):
#   diagnosed_binary  — history of diagnosed concussion
#   total_binary      — history of any reported concussion
#   repeted_binary    — history of repeated concussions (note: variable name
#                       preserved from original data for compatibility)
#   sport_binary      — history of contact sport participation
#
# Biomarkers (natural log-transformed):
#   pre_ptau217_ln, pre_gfap_ln, pre_nfl_ln,
#   pre_BDNF_ln, pre_il10_ln, pre_tnfa_ln
# =============================================================================

# ---- Libraries ---------------------------------------------------------------
library(readxl)
library(dplyr)
library(tidyr)
library(stats)
library(writexl)
library(ggplot2)
library(ggsignif)
library(effectsize)
library(janitor)
library(pROC)
library(gridExtra)


# ---- Load data ---------------------------------------------------------------
df <- read_excel("Aim1_R.xlsx", sheet = "Sheet2")

# Ensure key columns are numeric
df <- df %>%
  mutate(
    Age               = as.numeric(Age),
    Educ              = as.numeric(Educ),
    Time_Since_Recent = as.numeric(Time_Since_Recent)
  )

# Replace missing Time_Since_Recent with 0
# (participants with no injury history have no time-since-injury value)
df$Time_Since_Recent[is.na(df$Time_Since_Recent)] <- 0

# Convenience vectors
biomarkers_ln <- c("pre_ptau217_ln", "pre_gfap_ln", "pre_nfl_ln",
                   "pre_BDNF_ln", "pre_il10_ln", "pre_tnfa_ln")

binary_vars <- c("diagnosed_binary", "total_binary", "repeted_binary", "sport_binary")

group_labels <- c(
  diagnosed_binary = "Diagnosed Concussion",
  total_binary     = "Total Reported Concussion",
  repeted_binary   = "Multiple Concussions",
  sport_binary     = "Contact Sport History"
)

biomarker_labels <- c(
  pre_ptau217_ln = "pTau-217",
  pre_gfap_ln    = "GFAP",
  pre_nfl_ln     = "NfL",
  pre_BDNF_ln    = "BDNF",
  pre_il10_ln    = "IL-10",
  pre_tnfa_ln    = "TNF-α"
)


# =============================================================================
# SECTION 1: Demographic Summary Tables and Group Comparisons
# =============================================================================

#' Produce a demographic summary table and group-comparison statistics
#' for a given binary grouping variable.
#'
#' @param group_var  Column name (string) of the binary outcome variable.
#' @param data       Data frame.
summarise_demographics <- function(group_var, data) {

  cat("\n", strrep("=", 60), "\n")
  cat("Demographics by:", group_labels[group_var], "\n")
  cat(strrep("=", 60), "\n")

  # Summary table
  tbl <- data %>%
    group_by(.data[[group_var]]) %>%
    summarise(
      N                    = n(),
      Male                 = sum(Sex == "Male",   na.rm = TRUE),
      Female               = sum(Sex == "Female", na.rm = TRUE),
      Age_mean             = mean(Age,               na.rm = TRUE),
      Age_sd               = sd(Age,                 na.rm = TRUE),
      Educ_mean            = mean(Educ,              na.rm = TRUE),
      Educ_sd              = sd(Educ,                na.rm = TRUE),
      Time_Since_mean      = mean(Time_Since_Recent, na.rm = TRUE),
      Time_Since_sd        = sd(Time_Since_Recent,   na.rm = TRUE),
      MMSE_mean            = mean(MMSE,              na.rm = TRUE),
      MMSE_sd              = sd(MMSE,                na.rm = TRUE),
      .groups = "drop"
    )
  print(tbl)

  # Group comparisons
  cat("\nT-tests (continuous) and chi-square (sex):\n")
  print(t.test(Age               ~ .data[[group_var]], data = data, var.equal = TRUE))
  print(t.test(Educ              ~ .data[[group_var]], data = data, var.equal = TRUE))
  print(t.test(Time_Since_Recent ~ .data[[group_var]], data = data, var.equal = TRUE))
  print(chisq.test(table(data[[group_var]], data$Sex)))

  invisible(tbl)
}

for (gv in binary_vars) {
  summarise_demographics(gv, df)
}

# Contingency table: overlap across all four group definitions
overlap_summary <- df %>%
  group_by(total_binary, diagnosed_binary, repeted_binary, sport_binary) %>%
  tally() %>%
  adorn_totals("row")

cat("\nGroup overlap summary:\n")
print(overlap_summary)


# =============================================================================
# SECTION 2: Biomarker Group Differences (Independent t-tests + FDR)
# =============================================================================

# Run t-tests for all biomarkers × all group variables,
# and store results in a single data frame.

biomarker_results <- data.frame(
  Group_Variable = character(),
  Biomarker      = character(),
  Mean_Group_0   = numeric(),
  Mean_Group_1   = numeric(),
  t_statistic    = numeric(),
  p_value        = numeric(),
  stringsAsFactors = FALSE
)

for (gv in binary_vars) {
  cat("\n", strrep("-", 50), "\n")
  cat("Group variable:", group_labels[gv], "\n")
  cat(strrep("-", 50), "\n")

  for (bm in biomarkers_ln) {
    tst  <- t.test(df[[bm]] ~ df[[gv]], var.equal = TRUE, na.action = na.omit)
    mnst <- aggregate(df[[bm]], list(df[[gv]]), mean, na.rm = TRUE)

    cat(sprintf("  %s: t = %.3f, p = %.4f\n",
                biomarker_labels[bm], tst$statistic, tst$p.value))

    biomarker_results <- bind_rows(biomarker_results, data.frame(
      Group_Variable = gv,
      Biomarker      = bm,
      Mean_Group_0   = mnst$x[mnst$Group.1 == 0],
      Mean_Group_1   = mnst$x[mnst$Group.1 == 1],
      t_statistic    = tst$statistic,
      p_value        = tst$p.value
    ))
  }

  # FDR correction within this group variable
  idx <- biomarker_results$Group_Variable == gv
  biomarker_results$p_adjusted_fdr[idx] <- p.adjust(
    biomarker_results$p_value[idx], method = "fdr"
  )
}

cat("\nFull biomarker results table:\n")
print(biomarker_results)

write_xlsx(biomarker_results, "biomarker_ttest_results.xlsx")


# =============================================================================
# SECTION 3: Biomarker Visualizations (Boxplots by Group)
# =============================================================================

# Per-biomarker fill colours: (No group, Yes group)
biomarker_colours <- list(
  pTau217 = c("No" = "lightblue",   "Yes" = "royalblue3"),
  GFAP    = c("No" = "lightgreen",  "Yes" = "forestgreen"),
  NfL     = c("No" = "pink",        "Yes" = "deeppink"),
  BDNF    = c("No" = "violet",      "Yes" = "mediumpurple"),
  `IL-10` = c("No" = "darkorange",  "Yes" = "orangered3"),
  `TNF-α` = c("No" = "turquoise",   "Yes" = "darkturquoise")
)

#' Create a faceted boxplot of all six biomarkers for a given binary group.
#'
#' @param group_var  Column name of the binary outcome variable.
#' @param x_label   X-axis label (e.g. "History of Diagnosed Concussion").
#' @param data       Data frame.
plot_biomarkers <- function(group_var, x_label, data) {

  bm_map <- setNames(names(biomarker_labels), biomarker_labels)  # label → colname

  # Pivot to long format
  dat_long <- data %>%
    pivot_longer(cols = all_of(biomarkers_ln),
                 names_to = "Biomarker", values_to = "Value") %>%
    mutate(
      Group    = factor(.data[[group_var]], levels = c(0, 1), labels = c("No", "Yes")),
      Biomarker = factor(
        biomarker_labels[Biomarker],
        levels = names(biomarker_colours)
      )
    ) %>%
    filter(!is.na(Group))

  # Assign fill colour per biomarker × group combination
  dat_long <- dat_long %>%
    rowwise() %>%
    mutate(fill_col = biomarker_colours[[as.character(Biomarker)]][as.character(Group)]) %>%
    ungroup()

  ggplot(dat_long, aes(x = Group, y = Value, fill = fill_col)) +
    geom_boxplot(outlier.shape = 3) +
    geom_jitter(width = 0.2, size = 2, colour = "black", alpha = 0.7) +
    scale_fill_identity() +
    facet_wrap(~Biomarker, scales = "free_y") +
    labs(x = x_label, y = "ln Biomarker Level") +
    theme_minimal() +
    theme(
      legend.position   = "none",
      panel.grid.major  = element_blank(),
      panel.grid.minor  = element_blank(),
      plot.background   = element_blank(),
      panel.background  = element_blank(),
      axis.title.x      = element_text(size = 14, margin = margin(t = 15)),
      axis.title.y      = element_text(size = 14),
      strip.text        = element_text(size = 14, face = "bold", margin = margin(b = 20)),
      axis.text.x       = element_text(size = 12),
      panel.spacing     = unit(2, "lines"),
      strip.placement   = "top"
    )
}

# Generate and save one plot per group variable
plot_configs <- list(
  diagnosed_binary = "History of Diagnosed Concussion",
  total_binary     = "History of Reported Concussion",
  repeted_binary   = "History of Multiple Concussions",
  sport_binary     = "History of Contact Sport"
)

for (gv in names(plot_configs)) {
  p <- plot_biomarkers(gv, plot_configs[[gv]], df)
  ggsave(
    filename = paste0("Figure_biomarkers_", gv, ".pdf"),
    plot     = p,
    width    = 10, height = 7, units = "in"
  )
}


# =============================================================================
# SECTION 4: Linear Regression — Predictors of Biomarker Levels
# =============================================================================

# Predictors: years of sport participation, time since most recent injury,
# total number of concussions, age, and sex.
# (Number_Conc_Total column name preserved from original data.)

predictors <- "Years_Sport + Time_Since_Recent + Number_Conc_Total...9 + Age + Sex"

lm_models <- list(
  NfL     = lm(as.formula(paste("pre_nfl_ln ~",     predictors)), data = df),
  pTau217 = lm(as.formula(paste("pre_ptau217_ln ~", predictors)), data = df),
  IL10    = lm(as.formula(paste("pre_il10_ln ~",    predictors)), data = df),
  TNFa    = lm(as.formula(paste("pre_tnfa_ln ~",    predictors)), data = df),
  GFAP    = lm(as.formula(paste("pre_gfap_ln ~",    predictors)), data = df),
  BDNF    = lm(as.formula(paste("pre_BDNF_ln ~",    predictors)), data = df)
)

for (nm in names(lm_models)) {
  cat("\n", strrep("=", 50), "\n")
  cat("Linear regression —", nm, "\n")
  cat(strrep("=", 50), "\n")
  print(summary(lm_models[[nm]]))
}


# =============================================================================
# SECTION 5: Cognitive Performance Group Comparisons
# =============================================================================

# Variables SDM_Oral_Raw through DS_SS are cognitive test scores.
# Run independent t-tests with BH FDR correction for each group variable.

run_cognitive_ttests <- function(group_var, data) {

  cat("\n", strrep("=", 60), "\n")
  cat("Cognitive comparisons by:", group_labels[group_var], "\n")
  cat(strrep("=", 60), "\n")

  cog_vars <- data %>%
    select(SDM_Oral_Raw:DS_SS) %>%
    mutate(across(everything(), as.numeric))

  group_fac <- as.factor(data[[group_var]])

  results <- data.frame(
    Variable    = character(),
    Mean_Group0 = numeric(),
    SD_Group0   = numeric(),
    Mean_Group1 = numeric(),
    SD_Group1   = numeric(),
    t_statistic = numeric(),
    df          = numeric(),
    p_value     = numeric(),
    cohen_d     = numeric(),
    stringsAsFactors = FALSE
  )

  for (v in colnames(cog_vars)) {
    tmp <- na.omit(data.frame(value = cog_vars[[v]], group = group_fac))

    if (length(unique(tmp$group)) < 2) next

    tst  <- t.test(value ~ group, data = tmp, var.equal = TRUE)
    cd   <- cohens_d(value ~ group, data = tmp)
    grps <- tmp %>%
      group_by(group) %>%
      summarise(M = mean(value), S = sd(value), .groups = "drop")

    results <- bind_rows(results, data.frame(
      Variable    = v,
      Mean_Group0 = grps$M[grps$group == 0],
      SD_Group0   = grps$S[grps$group == 0],
      Mean_Group1 = grps$M[grps$group == 1],
      SD_Group1   = grps$S[grps$group == 1],
      t_statistic = tst$statistic,
      df          = tst$parameter,
      p_value     = tst$p.value,
      cohen_d     = cd$Cohens_d
    ))
  }

  results$p_fdr <- p.adjust(results$p_value, method = "BH")
  print(results)
  invisible(results)
}

cog_results_list <- lapply(binary_vars, run_cognitive_ttests, data = df)

# Save cognitive results to Excel (one sheet per group variable)
names(cog_results_list) <- binary_vars
write_xlsx(cog_results_list, "cognitive_ttest_results.xlsx")


# =============================================================================
# SECTION 6: ROC Analysis — Combined Biomarker Model with LOOCV
#
# All biomarker analyses were prespecified.
# LOOCV is used to provide cross-validated AUC estimates appropriate
# for the sample size (n ≈ 51–61 depending on outcome).
# =============================================================================

outcomes <- list(
  diagnosed_binary = "diagnosed_binary",
  total_binary     = "total_binary",
  repeted_binary   = "repeted_binary",
  sport_binary     = "sport_binary"
)

outcome_labels <- c(
  diagnosed_binary = "Diagnosed Concussion",
  total_binary     = "Total Reported Concussion",
  repeted_binary   = "Multiple Concussions",
  sport_binary     = "Contact Sport History"
)

# ---- Helper: fit GLM and extract ROC for one predictor ----------------------
get_roc <- function(data, predictor, outcome) {
  formula <- as.formula(paste(outcome, "~", predictor))
  fit     <- glm(formula, data = data, family = binomial)
  preds   <- predict(fit, type = "response")
  roc(data[[outcome]], preds, quiet = TRUE)
}

# ---- In-sample ROC curves ---------------------------------------------------
standard_roc_results <- list()

for (nm in names(outcomes)) {
  outcome_col <- outcomes[[nm]]

  dat <- df %>%
    select(all_of(c(outcome_col, biomarkers_ln))) %>%
    drop_na()
  dat[[outcome_col]] <- as.numeric(dat[[outcome_col]])

  # Individual biomarkers
  indiv_rocs       <- lapply(biomarkers_ln, function(b) get_roc(dat, b, outcome_col))
  names(indiv_rocs) <- biomarkers_ln

  # Combined model
  combined_formula <- as.formula(
    paste(outcome_col, "~", paste(biomarkers_ln, collapse = " + "))
  )
  combined_fit  <- glm(combined_formula, data = dat, family = binomial)
  combined_pred <- predict(combined_fit, type = "response")
  combined_roc  <- roc(dat[[outcome_col]], combined_pred, quiet = TRUE)

  standard_roc_results[[nm]] <- list(
    individual = indiv_rocs,
    combined   = combined_roc,
    n          = nrow(dat)
  )

  cat(sprintf("\n--- %s (n=%d) ---\n", outcome_labels[nm], nrow(dat)))
  cat(sprintf("  Combined AUC (in-sample): %.3f\n", auc(combined_roc)))
  for (b in biomarkers_ln) {
    cat(sprintf("  %s AUC: %.3f\n", biomarker_labels[b], auc(indiv_rocs[[b]])))
  }
}

# ---- Leave-One-Out Cross-Validation (LOOCV) ---------------------------------
loocv_roc_results <- list()

for (nm in names(outcomes)) {
  outcome_col <- outcomes[[nm]]

  dat <- df %>%
    select(all_of(c(outcome_col, biomarkers_ln))) %>%
    drop_na()
  dat[[outcome_col]] <- as.numeric(dat[[outcome_col]])
  n <- nrow(dat)

  loo_preds  <- numeric(n)
  loo_labels <- numeric(n)

  for (i in seq_len(n)) {
    train <- dat[-i, ]
    test  <- dat[i,  ]

    fit <- glm(
      as.formula(paste(outcome_col, "~", paste(biomarkers_ln, collapse = " + "))),
      data   = train,
      family = binomial
    )
    loo_preds[i]  <- predict(fit, newdata = test, type = "response")
    loo_labels[i] <- test[[outcome_col]]
  }

  loo_roc <- roc(loo_labels, loo_preds, quiet = TRUE)
  loocv_roc_results[[nm]] <- loo_roc

  cat(sprintf("\nLOOCV — %s: AUC = %.3f (95%% CI: %.3f–%.3f)\n",
              outcome_labels[nm],
              auc(loo_roc),
              ci(loo_roc)[1],
              ci(loo_roc)[3]))
}

# ---- Summary table: in-sample vs. LOOCV AUC ---------------------------------
summary_auc <- data.frame(
  Outcome      = outcome_labels[names(outcomes)],
  InSample_AUC = sapply(names(outcomes), function(nm)
    round(auc(standard_roc_results[[nm]]$combined), 3)),
  LOOCV_AUC    = sapply(names(outcomes), function(nm)
    round(auc(loocv_roc_results[[nm]]), 3)),
  LOOCV_CI_lo  = sapply(names(outcomes), function(nm)
    round(ci(loocv_roc_results[[nm]])[1], 3)),
  LOOCV_CI_hi  = sapply(names(outcomes), function(nm)
    round(ci(loocv_roc_results[[nm]])[3], 3))
)

cat("\n\n==== SUMMARY: In-sample vs. LOOCV AUC ====\n")
print(summary_auc, row.names = FALSE)

# ---- Individual biomarker AUCs ----------------------------------------------
cat("\n==== Individual biomarker AUCs by outcome ====\n")
for (nm in names(outcomes)) {
  cat(sprintf("\n%s:\n", outcome_labels[nm]))
  for (b in biomarkers_ln) {
    cat(sprintf("  %s: %.3f\n", biomarker_labels[b],
                auc(standard_roc_results[[nm]]$individual[[b]])))
  }
}

# ---- ROC curve plots (in-sample + LOOCV per panel) --------------------------
make_roc_df <- function(roc_obj, label) {
  data.frame(
    FPR   = 1 - roc_obj$specificities,
    TPR   = roc_obj$sensitivities,
    label = label
  )
}

plot_roc_panel <- function(nm) {
  res <- standard_roc_results[[nm]]
  loo <- loocv_roc_results[[nm]]

  df_plot <- bind_rows(
    make_roc_df(res$combined, sprintf("In-sample (AUC = %.3f)", auc(res$combined))),
    make_roc_df(loo,          sprintf("LOOCV (AUC = %.3f)",     auc(loo)))
  )

  ggplot(df_plot, aes(x = FPR, y = TPR, colour = label, linetype = label)) +
    geom_line(linewidth = 0.9) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
    scale_colour_manual(values = c("#2166AC", "#D6604D")) +
    scale_linetype_manual(values = c("solid", "longdash")) +
    labs(
      title    = outcome_labels[nm],
      x        = "1 − Specificity",
      y        = "Sensitivity",
      colour   = NULL,
      linetype = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      legend.position = "bottom",
      plot.title      = element_text(face = "bold", size = 12)
    )
}

roc_panels <- lapply(names(outcomes), plot_roc_panel)

combined_roc_plot <- grid.arrange(
  roc_panels[[1]], roc_panels[[2]], roc_panels[[3]], roc_panels[[4]],
  ncol = 2,
  top  = "ROC Curves: Combined Biomarker Model (ln-transformed)\nIn-sample vs. Leave-One-Out Cross-Validation"
)

ggsave("Figure5_ROC_LOOCV.pdf",
       plot = combined_roc_plot, width = 8.5, height = 7, units = "in")

ggsave("Figure5_ROC_LOOCV.tiff",
       plot = combined_roc_plot, width = 8.5, height = 7, units = "in", dpi = 300)

cat("\nPlots saved: Figure5_ROC_LOOCV.pdf / .tiff\n")
cat("\nAnalysis complete.\n")
