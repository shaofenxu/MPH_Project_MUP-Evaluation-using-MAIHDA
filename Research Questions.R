#=========================================================================================================
#Research Question Addressing
#Author: 3014533X 
#=========================================================================================================

rm(list=ls())

library(dplyr)
library(glmmTMB)
library(gt)
library(purrr)
library(tidyr)
library(emmeans)
library(performance)   
library(parameters)
library(tidyverse)
library(writexl)
library(tibble)

setwd("")

#Import data exported from 2017 and 2019 IMAIHDA analyses
RQ_2017 <- read.csv("RQ_2017")
RQ_2019 <- read.csv("RQ_2019")

#=========================================================================================================
#Research Question 1
#=========================================================================================================
#Prepare bootstrapping
set.seed(2025)
R    <- 1000

#Bootstrapping
boot_diffs <- replicate(R, {
  samp17 <- RQ_2017 %>% sample_n(n(), replace = TRUE)
  samp19 <- RQ_2019 %>% sample_n(n(), replace = TRUE)
  
  m17 <- glmmTMB(drating ~ 1 + (1|strata),
                 data    = samp17,
                 weights = int17wt,
                 family  = tweedie(link = "log"))
  m19 <- glmmTMB(drating ~ 1 + (1|strata),
                 data    = samp19,
                 weights = int19wt,
                 family  = tweedie(link = "log"))
  
  b17 <- as.numeric(fixef(m17)$cond["(Intercept)"])
  b19 <- as.numeric(fixef(m19)$cond["(Intercept)"])
  
  b17 - b19
})

boot_diffs_flipped_sign <- -boot_diffs

#95% CI
ci <- quantile(boot_diffs_flipped_sign, c(0.025, 0.975))
ci

#p-value
p_two_sided <- 2 * min(
  mean(boot_diffs_flipped_sign <= 0),
  mean(boot_diffs_flipped_sign >= 0)
)
p_two_sided

#Effect size
effect_size_log_scale <- mean(boot_diffs_flipped_sign)
effect_size_log_scale

#Correct back-transformation
percent_change <- (exp(effect_size_log_scale) - 1) * 100

#CI for percentage change
percent_ci_lower <- (exp(ci[1]) - 1) * 100
percent_ci_upper <- (exp(ci[2]) - 1) * 100

#Format as a percentage string
Percent_Change_Formatted <- paste0(round(percent_change, 1), "%")

#Prepare table
results_gt <- data.frame(
  Variable = "PWGM Difference",
  Effect_Size = round(effect_size_log_scale, 3),
  CI_Lower = round(ci[1], 3),
  CI_Upper = round(ci[2], 3),
  P_Value = ifelse(p_two_sided < 0.001, "< 0.001", round(p_two_sided, 3)),
  Percent_Change = paste0(round(percent_change, 1), "%"),
  Percent_CI_Lower = paste0(round(percent_ci_lower, 1), "%"),
  Percent_CI_Upper = paste0(round(percent_ci_upper, 1), "%")
)

#Build table
gt_table <- results_gt %>%
  gt() %>%
  tab_header(
    title = "RQ1: 2017-2019 Overall Average Weekly Consumed Units Change (Survey-Weighted)",
    subtitle = md("Model 1's *β*₀ (PWGM) Difference in Logged- and Raw-Scale")
  ) %>%
  cols_label(
    Variable = "",
    CI_Lower = "95% CI Lower",
    CI_Upper = "95% CI Upper", 
    P_Value = md("*p*-Value"),
    Effect_Size = "Effect Size",
    Percent_Change = "Raw Effect Size (%)",
    Percent_CI_Lower = "Raw 95% CI Lower (%)",
    Percent_CI_Upper = "Raw 95% CI Upper (%)"
  ) %>%
  tab_style(
    style = cell_text(align = "center"),
    locations = cells_body(columns = c(CI_Lower, CI_Upper, P_Value, Effect_Size))
  ) %>%
  tab_style(
    style = cell_text(align = "left"),
    locations = cells_body(columns = Variable)
  ) %>%
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_column_labels()
  )

print(gt_table)

#=========================================================================================================
#Research Question 2
#=========================================================================================================
#Harmonise names and datasets
RQ2_2017 <- RQ_2017 %>% rename(SIMD_RPa = SIMD16_RPa)
RQ2_2019 <- RQ_2019 %>% rename(SIMD_RPa = SIMD20_RPa)

#Fit Model 2 and compute Δμ for any grouping var
get_diff_tmb <- function(d17, d19, grp,
                         wt17 = "int17wt", wt19 = "int19wt",
                         outcome = "drating") {
  fmla <- reformulate(
    termlabels = c("Sex", "age_group", "SIMD_RPa", "(1|strata)"),
    response   = outcome
  )
  
  m17 <- glmmTMB(fmla, data = d17, weights = d17[[wt17]], family = tweedie(link = "log"))
  m19 <- glmmTMB(fmla, data = d19, weights = d19[[wt19]], family = tweedie(link = "log"))
  
  em17 <- emmeans(m17, specs = as.formula(paste0("~", grp)))
  em19 <- emmeans(m19, specs = as.formula(paste0("~", grp)))
  
  mu17 <- summary(em17)$emmean
  mu19 <- summary(em19)$emmean
  
  setNames(mu19 - mu17, levels(d17[[grp]]))
}

#Bootstrap wrapper around get_diff_tmb()
bootstrap_diff_tmb <- function(grp, nboot = 1000, seed = 2025) {
  set.seed(seed)
  boots <- replicate(nboot, {
    b17 <- RQ2_2017[sample(nrow(RQ2_2017), replace = TRUE), ]
    b19 <- RQ2_2019[sample(nrow(RQ2_2019), replace = TRUE), ]
    get_diff_tmb(b17, b19, grp)
  }, simplify = "array")
  list(
    mean = rowMeans(boots),
    ci   = apply(boots, 1, quantile, c(0.025, 0.975))
  )
}

#Run the bootstraps
res_sex_tmb  <- bootstrap_diff_tmb("Sex")
res_age_tmb  <- bootstrap_diff_tmb("age_group")
res_simd_tmb <- bootstrap_diff_tmb("SIMD_RPa")

#Prepare table
make_tbl <- function(res, varname) {
  log_est  <- res$mean      # Already corrected above
  ci_lo    <- res$ci[1, ]   # Lower CI
  ci_hi    <- res$ci[2, ]   # Upper CI
  
  SE       <- (ci_hi - ci_lo)/(2*1.96)
  pnum     <- 2*pnorm(-abs(log_est/SE))
  plbl     <- if_else(pnum<.001,"<0.001",sprintf("%.3f",pnum))
  
  pct       <- (exp(log_est)-1)*100  
  pct_lo    <- (exp(ci_lo)  -1)*100
  pct_hi    <- (exp(ci_hi)  -1)*100
  
  tibble(
    `Explanatory Variable`         = varname,
    `Category (Group)`             = names(log_est),
    `Effect Size`                  = log_est,
    `95% CI`                       = sprintf("%.3f – %.3f", ci_lo, ci_hi),
    `p_value`                      = plbl,
    `Raw Effect Size(%)`           = sprintf("%.1f%%", pct),
    `Raw 95% CI (%)`               = sprintf("%.1f%% – %.1f%%", pct_lo, pct_hi)
  )
}

#Bind the three tables
tbl_all <- bind_rows(
  make_tbl(res_sex_tmb,  "Sex"),
  make_tbl(res_age_tmb,  "Age Group"),
  make_tbl(res_simd_tmb, "SIMD Quintile")
)

#Render with GT
gt(tbl_all,
   rowname_col   = "Category (Group)",
   groupname_col = "Explanatory Variable"
) %>%
  tab_header(
    title    = "RQ2: 2017-2019 Average Units Change (Survey-Weighted) by Sociodemographics",
    subtitle = "Logged- and Raw-Scale Differences Based on Fully-Adjusted Model 2"
  ) %>%
  fmt_number(
    columns  = c(`Effect Size`),
    decimals = 3
  ) %>%
  cols_label(p_value = md("*p*-Value")
  ) %>%
  opt_row_striping()

#=========================================================================================================
#Research Question 3
#=========================================================================================================
#Rename SIMD
RQT_2017 <- RQ_2017 %>% rename(SIMD_RPa = SIMD16_RPa)
RQT_2019 <- RQ_2019 %>% rename(SIMD_RPa = SIMD20_RPa)

#Non-parametric bootstrap with error handling
set.seed(2025)
nboot <- 1000
boot_stats <- replicate(nboot, {
  RQ3_2017_samp <- RQT_2017[sample(nrow(RQT_2017), replace = TRUE), ]
  RQ3_2019_samp <- RQT_2019[sample(nrow(RQT_2019), replace = TRUE), ]
  
  tryCatch({
    b17 <- glmmTMB(drating ~ Sex + age_group + SIMD_RPa + (1 | strata),
                   data = RQ3_2017_samp, weights = RQ3_2017_samp$int17wt,
                   family = tweedie(link = "log"))
    b19 <- glmmTMB(drating ~ Sex + age_group + SIMD_RPa + (1 | strata),
                   data = RQ3_2019_samp, weights = RQ3_2019_samp$int19wt,
                   family = tweedie(link = "log"))
    
    sv17 <- if (!is.null(summary(b17)$varcor$cond$strata)) {
      summary(b17)$varcor$cond$strata[1,1]
    } else { 0 }
    
    sv19 <- if (!is.null(summary(b19)$varcor$cond$strata)) {
      summary(b19)$varcor$cond$strata[1,1]
    } else { 0 }
    
    c(delta_var = sv19 - sv17)
    
  }, error = function(e) {
    message("Error in bootstrap iteration (model fitting): ", e$message)
    c(delta_var = NA) 
  })
}, simplify = "array")

#Remove failed iterations
boot_stats <- boot_stats[, !is.na(boot_stats[1, ])]
cat("Successfully completed", ncol(boot_stats), "out of", nboot, "bootstrap iterations\n")

#Summarise bootstrap replicates
boot_df <- as.data.frame(t(boot_stats))
names(boot_df) <- c("delta_var") 

summarise_boot <- function(x) {
  x <- x[!is.na(x)]
  est   <- mean(x)
  ci    <- quantile(x, c(0.025, 0.975))
  se    <- sd(x)  
  pval  <- 2 * pnorm(-abs(est / se))
  p_lbl <- ifelse(pval < 0.001, "<0.001", sprintf("%.3f", pval))
  tibble(
    est   = est,
    lo    = ci[1],
    hi    = ci[2],
    p_lbl = p_lbl,
  )
}

res_var <- summarise_boot(boot_df$delta_var)

#Prepare gt table
tbl_q3 <- tibble(
  Parameter   = c(
    md("Random Intercept Variance *τ*<sub>00</sub> Difference")
  ),
  `Effect Size` = c(res_var$est),
  `95% CI`      = c(
    sprintf("%.3f – %.3f", res_var$lo,  res_var$hi)
  ),
  `p-value`     = c(res_var$p_lbl)
)

#Render GT
gt_table <- tbl_q3 %>%
  gt() %>% 
  tab_header(
    title    = "RQ3: 2017-2019 Interaction Effect Change on Average Units (Survey-Weighted)",
    subtitle = md("Logged Random Intercept Variances' Difference between Fully-Adjusted Model 2")
  ) %>%
  fmt_number(
    columns = c(`Effect Size`),
    decimals = 3
  ) %>%
  fmt_markdown(
    columns = c(`Parameter`, `p-value`)
  ) %>%
  cols_label(
    `p-value` = md("*p*-Value")
  ) %>%
  opt_row_striping()

print(gt_table)


#=========================================================================================================
# Parametric Bootstrap: Fully Adjusted Model 2 Predicted Means Comparison
#=========================================================================================================
cat("Preparing temporary dataframes for modeling...\n")

# Create and prepare the dataframe for 2017
data_2017_clean <- RQ_2017 %>%
  separate(
    col = strata, 
    into = c("sex", "age", "simd"), 
    sep = ", ", 
    remove = FALSE
  ) %>%
  rename(weight = int17wt)

# Create and prepare the dataframe for 2019
data_2019_clean <- RQ_2019 %>%
  separate(
    col = strata, 
    into = c("sex", "age", "simd"), 
    sep = ", ", 
    remove = FALSE
  ) %>%
  rename(weight = int19wt) 

cat("Temporary dataframes created and weight columns standardized. ✅\n")

# Fit the Initial Models (Now using the standardized 'weight' column)
cat("Fitting the initial models...\n")

fit_2017 <- glmmTMB(
  drating ~ sex + age + simd + (1 | strata),
  data = data_2017_clean, 
  weights = weight, # <-- Use the new standardized name
  family = tweedie()
)

fit_2019 <- glmmTMB(
  drating ~ sex + age + simd + (1 | strata),
  data = data_2019_clean, 
  weights = weight, # <-- Use the new standardized name
  family = tweedie()
)

cat("Initial models fitted successfully. ✅\n")

#Bootstrapping
set.seed(42)
R <- 1000 # Number of bootstrap replicates
results_list <- list()

cat("Starting parametric bootstrap loop (with refitting) for", R, "replicates...\n")

for (i in 1:R) {
  sim_data_2017 <- data_2017_clean
  sim_data_2017$drating <- simulate(fit_2017, nsim = 1)[[1]]
  
  sim_data_2019 <- data_2019_clean
  sim_data_2019$drating <- simulate(fit_2019, nsim = 1)[[1]]
  
  refit_2017 <- suppressWarnings(glmmTMB(
    drating ~ sex + age + simd + (1 | strata),
    data = sim_data_2017,
    weights = weight,
    family = tweedie()
  ))
  
  refit_2019 <- suppressWarnings(glmmTMB(
    drating ~ sex + age + simd + (1 | strata),
    data = sim_data_2019,
    weights = weight,
    family = tweedie()
  ))
  
  preds_17 <- data_2017_clean %>%
    mutate(pred_link = predict(refit_2017, newdata = ., type = "link")) %>%
    group_by(strata) %>%
    summarise(mean_pred = weighted.mean(pred_link, w = weight, na.rm = TRUE))
  
  preds_19 <- data_2019_clean %>%
    mutate(pred_link = predict(refit_2019, newdata = ., type = "link")) %>%
    group_by(strata) %>%
    summarise(mean_pred = weighted.mean(pred_link, w = weight, na.rm = TRUE))
  
  diffs_df <- data.frame(strata = all_strata_names) %>%
    left_join(preds_17, by = "strata") %>%
    rename(pred_17 = mean_pred) %>%
    left_join(preds_19, by = "strata") %>%
    rename(pred_19 = mean_pred)
  
  results_list[[i]] <- diffs_df$pred_19 - diffs_df$pred_17
  
  if (i %% 50 == 0) cat("... completed iteration", i, "of", R, "\n")
}

cat("Bootstrap complete.\n")

#Convert results into a matrix
results_matrix <- do.call(rbind, results_list)
colnames(results_matrix) <- all_strata_names

#Initialize an empty data frame
final_results <- data.frame()

#Loop through each stratum to calculate CIs, p-values, etc.
for (stratum_name in colnames(results_matrix)) {
  bootstrap_distribution <- na.omit(results_matrix[, stratum_name])
  
  if (length(bootstrap_distribution) < 20) next
  
  mean_diff_log <- mean(bootstrap_distribution)
  ci_log <- quantile(bootstrap_distribution, probs = c(0.025, 0.975))
  p_value <- 2 * min(mean(bootstrap_distribution > 0), mean(bootstrap_distribution < 0))
  
  raw_change_pct <- (exp(mean_diff_log) - 1) * 100
  raw_ci_pct <- (exp(ci_log) - 1) * 100
  
  log_effect_ci_str <- sprintf("%.2f (%.2f, %.2f)", mean_diff_log, ci_log[1], ci_log[2])
  raw_pct_change_ci_str <- sprintf("%.1f%% (%.1f%%, %.1f%%)", raw_change_pct, raw_ci_pct[1], raw_ci_pct[2])
  
  final_results <- bind_rows(final_results, data.frame(
    stratum = stratum_name,
    log_effect_ci = log_effect_ci_str,
    raw_pct_change_ci = raw_pct_change_ci_str, # Add new formatted raw CI string
    p_value = p_value
  ))
}

#Create the gt table for ALL strata
if (nrow(final_results) > 0) {
  all_strata_results <- final_results %>%
    mutate(p_value = as.numeric(p_value)) %>%
    arrange(p_value) 
  
  if (nrow(all_strata_results) > 0) {
    gt_table <- all_strata_results %>%
      select(stratum, log_effect_ci, raw_pct_change_ci, p_value) %>% 
      gt() %>%
      cols_label(
        stratum = "Stratum (Sex:age_group:SIMD)",
        log_effect_ci = "Logged Effect Size (95% CI)",
        raw_pct_change_ci = "Raw Effect Size (95% CI)", # Update label
        p_value = md("*P*-Value")
      ) %>%
      fmt_number(
        columns = p_value,
        decimals = 3
      ) %>%
      tab_header(
        title = "2017-2019 Model 2 Predicted Average Drinking Unit Change by Stratum (Survey-Weighted)",
        subtitle = "Log- and Raw-Scale Predicted Mean Differences via Parametric Bootstrapping" 
      )
    
    print(gt_table)
    
  }
} else {
  print("Analysis complete, but no strata passed the quality check.")
}

#Create a list to store results
pairwise_results_list <- list()
all_strata_names <- colnames(results_matrix)
n_strata <- ncol(results_matrix)

cat("Performing pairwise comparisons...\n")

#Loop through all unique pairs of strata
for (i in 1:(n_strata - 1)) {
  for (j in (i + 1):n_strata) {
    
    diff_distribution <- results_matrix[, i] - results_matrix[, j]
    
    p_value <- 2 * min(mean(diff_distribution > 0), mean(diff_distribution < 0))
    
    pairwise_results_list[[length(pairwise_results_list) + 1]] <- data.frame(
      Stratum_A = all_strata_names[i],
      Stratum_B = all_strata_names[j],
      Mean_Log_Difference = mean(diff_distribution),
      P_Value = p_value
    )
  }
}

#Combine the list into a single data frame
pairwise_df <- do.call(rbind, pairwise_results_list)
cat("... all pairs compared.\n")

#Adjust p-values to control the False Discovery Rate (FDR)
pairwise_df$P_Value_Adjusted <- p.adjust(pairwise_df$P_Value, method = "BH")

#Filter for significant results
significant_pairs <- pairwise_df[which(pairwise_df$P_Value_Adjusted < 0.05), ]

# Sort by the smallest adjusted p-value
significant_pairs <- significant_pairs[order(significant_pairs$P_Value_Adjusted), ]

#Define the output file path
output_file <- "significant_pairwise_comparisons.xlsx"

#Check if there are any significant results before writing the file
if (nrow(significant_pairs) > 0) {
  
  write_xlsx(significant_pairs, path = output_file)
  
  cat(paste0("Success! ✅\nFound ", nrow(significant_pairs), 
             " significant comparisons.\nResults saved to '", output_file, "'\n"))
  
} else {
  
  cat("No statistically significant pairwise comparisons found after p-value adjustment.")
  
}

#====================================================================================
# Parametric Bootstrap for Model 2 Random Intercepts
#====================================================================================
set.seed(123)
R <- 1000
results_list <- list()
all_strata_names <- unique(c(levels(data_2017_clean$strata), levels(data_2019_clean$strata)))

cat("Starting parametric bootstrap for random intercepts (", R, "replicates)...\n")

for (i in 1:R) {
  sim_data_2017 <- data_2017_clean
  sim_data_2017$drating <- simulate(fit_2017, nsim = 1)[[1]]
  
  sim_data_2019 <- data_2019_clean
  sim_data_2019$drating <- simulate(fit_2019, nsim = 1)[[1]]
  
  refit_2017 <- suppressWarnings(glmmTMB(
    drating ~ sex + age + simd + (1 | strata),
    data = sim_data_2017, weights = weight, family = tweedie()
  ))
  
  refit_2019 <- suppressWarnings(glmmTMB(
    drating ~ sex + age + simd + (1 | strata),
    data = sim_data_2019, weights = weight, family = tweedie()
  ))
  
  ranef_17_raw <- ranef(refit_2017)$cond$strata
  ranef_19_raw <- ranef(refit_2019)$cond$strata
  
  vec_17 <- setNames(ranef_17_raw$`(Intercept)`, rownames(ranef_17_raw))
  vec_19 <- setNames(ranef_19_raw$`(Intercept)`, rownames(ranef_19_raw))
  
  aligned_17 <- vec_17[match(all_strata_names, names(vec_17))]
  aligned_19 <- vec_19[match(all_strata_names, names(vec_19))]
  
  aligned_17[is.na(aligned_17)] <- 0
  aligned_19[is.na(aligned_19)] <- 0
  
  diffs <- aligned_19 - aligned_17
  
  results_list[[i]] <- diffs
  
  if (i %% 100 == 0) cat("... completed iteration", i, "of", R, "\n")
}

cat("Bootstrap complete. Processing results...\n")

#Process Results and Create GT Table for All Strata
#====================================================================================
#Convert results into a matrix
results_matrix <- do.call(rbind, results_list)
colnames(results_matrix) <- all_strata_names

#Initialize an empty data frame for final results
final_results <- data.frame()

#Loop through each stratum to calculate stats
for (stratum_name in colnames(results_matrix)) {
  bootstrap_distribution <- na.omit(results_matrix[, stratum_name])
  
  if (length(bootstrap_distribution) < 20) next
  
  mean_diff <- mean(bootstrap_distribution)
  p_value <- 2 * min(mean(bootstrap_distribution > 0), mean(bootstrap_distribution < 0))
  ci <- quantile(bootstrap_distribution, probs = c(0.025, 0.975))
  
  effect_ci_str <- sprintf("%.2f (%.2f, %.2f)", mean_diff, ci[1], ci[2])
  
  final_results <- bind_rows(final_results, data.frame(
    stratum = stratum_name,
    change_in_intercept = effect_ci_str,
    p_value = p_value
  ))
}

#Remove the filtering step to include all results
all_results_sorted <- final_results %>%
  arrange(p_value)

#Create the gt table
if (nrow(all_results_sorted) > 0) {
  gt_table <- all_results_sorted %>%
    select(stratum, change_in_intercept, p_value) %>%
    gt() %>%
    cols_label(
      stratum = "Stratum (Sex:age_group:SIMD)",
      change_in_intercept = "Effect Size (95% CI)",
      p_value = md("*p*-Value")
    ) %>%
    fmt_number(
      columns = p_value,
      decimals = 3
    ) %>%
    tab_header(
      title = "2017-2019 Stratum-Level Interaction Effect Change (Survey-Weighted)",
      subtitle = md("Logged Fully-Adjusted Model 2's *u*<sub>*j*</sub> Differences via Parametric Bootstrapping")
    )
  
  print(gt_table)
  
} else {
  print("Analysis complete, but no strata passed the quality check.")
}

#Create a list to store results
pairwise_results_list <- list()
all_strata_names <- colnames(results_matrix)
n_strata <- ncol(results_matrix)

cat("Performing pairwise comparisons on random intercept changes...\n")

#Loop through all unique pairs of strata
for (i in 1:(n_strata - 1)) {
  for (j in (i + 1):n_strata) {
    
    diff_distribution <- results_matrix[, i] - results_matrix[, j]
    
    p_value <- 2 * min(mean(diff_distribution > 0), mean(diff_distribution < 0))
    
    pairwise_results_list[[length(pairwise_results_list) + 1]] <- data.frame(
      Stratum_A = all_strata_names[i],
      Stratum_B = all_strata_names[j],
      Mean_Difference = mean(diff_distribution),
      P_Value = p_value
    )
  }
}

#Combine the list into a single data frame
pairwise_df <- bind_rows(pairwise_results_list)
cat("... all pairs compared.\n")

#Adjust p-values for multiple comparisons
pairwise_df$P_Value_Adjusted <- p.adjust(pairwise_df$P_Value, method = "BH")

#Filter for significant results and sort
significant_pairs <- pairwise_df %>%
  filter(P_Value_Adjusted < 0.05) %>%
  arrange(P_Value_Adjusted)

#Write the significant pairs to an Excel file
output_file <- "significant_intercept_comparisons.xlsx"

if (nrow(significant_pairs) > 0) {
  write_xlsx(significant_pairs, path = output_file)
  
  cat(paste0("Success! ✅\nFound ", nrow(significant_pairs), 
             " significant pairwise comparisons.\nResults saved to '", output_file, "'\n"))
  
} else {
  cat("No statistically significant pairwise comparisons were found after p-value adjustment.")
}

