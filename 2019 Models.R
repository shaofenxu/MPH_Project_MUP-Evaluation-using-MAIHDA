#=========================================================================================================
#IMAIHDA for 2019 Data
#Author: 3014533X 
#=========================================================================================================

rm(list=ls())

library(dplyr)
library(haven)
library(tibble)
library(gt)
library(srvyr)
library(sjPlot)
library(broom.mixed)
library(ggplot2)
library(merTools)
library(flextable)
library(purrr)
library(openxlsx)
library(survey)
library(DHARMa)
library(gtsummary)
library(writexl)
library(ggeffects)   # predictions and significance testing
library(insight)     # extracting random effects variances
library(datawizard)  # data wrangling and preparation
library(parameters)  # model summaries
library(performance) # model fit indices, ICC
library(glmmTMB)     # multilevel modelling

setwd("")

#Import data
study_2019data <- read.csv("study_2019data")

#Numeric to factors, set labels as levels
IMAIHDA_2019 <- study_2019data |>
  to_factor(select = c("Sex", "age_group", "SIMD20_RPa"))

#Change labels for SIMD
IMAIHDA_2019 <- data_modify(IMAIHDA_2019, 
                            SIMD20_RPa = factor(SIMD20_RPa,
                                                levels = c("Least deprived", "2nd", "3rd", "4th", "Most deprived"),
                                                labels = c("1 (least deprived)", "2", "3", "4", "5 (most deprived)")
                            )
)

#Set intersectional strata variable
IMAIHDA_2019$strata <- ifelse(
  is.na(IMAIHDA_2019$Sex) | is.na(IMAIHDA_2019$age_group) | is.na(IMAIHDA_2019$SIMD20_RPa),
  NA_character_,
  paste0(IMAIHDA_2019$Sex, ", ", IMAIHDA_2019$age_group, ", ", IMAIHDA_2019$SIMD20_RPa)
)
IMAIHDA_2019$strata <- factor(IMAIHDA_2019$strata)
data_tabulate(IMAIHDA_2019$strata)

#=========================================================================================================
#Rank strata's N levels
#=========================================================================================================
#Get N per stratum and number of strata
counts <- table(IMAIHDA_2019$strata)
n_strata <- length(counts)

#Build summary tibble
summary_tbl <- tibble(
  `N's Level Per Stratum` = c(
    "80 or more", "50 or more", "30 or more",
    "20 or more", "10 or more", "Less than 10"
  ),
  `Strata Number` = c(
    sum(counts >= 80),
    sum(counts >= 50),
    sum(counts >= 30),
    sum(counts >= 20),
    sum(counts >= 10),
    sum(counts < 10)
  )
) %>%
  mutate(
    `Proportion (%) in Total Strata` =
      round(`Strata Number` / n_strata * 100, 1)
  )

#Render with title & subtitle
summary_tbl %>%
  gt() %>%
  tab_header(
    title    = "2019 Intersectional Strata Sample Size Rank",
    subtitle = "Levels of N Per Stratum (Survey-Weighted)"
  ) %>%
  cols_label(
    `N's Level Per Stratum`         = "N's Level Per Stratum",
    `Strata Number`                 = "Strata Number",
    `Proportion (%) in Total Strata` = "Proportion (%) in Total Strata"
  )

#=========================================================================================================
#Intersectional Strata Sample Characteristics
#=========================================================================================================
#Set numeric outcome
IMAIHDA_2019 <- IMAIHDA_2019 %>%
  mutate(drating = as.numeric(drating))

#Check your actual sample size
actual_sample_size <- nrow(IMAIHDA_2019)
cat("Actual sample size:", actual_sample_size, "\n")

#Specify survey design
design_srvyr <- IMAIHDA_2019 %>%
  as_survey_design(weights = int19wt)

#Compute both unweighted and weighted N per stratum
freq_tbl <- design_srvyr %>%
  group_by(strata) %>%
  summarize(
    N_unweighted = n(),
    N_weighted = as.numeric(survey_total(vartype = NULL))
  ) %>%
  ungroup() %>%
  mutate(
    N_weighted_rounded = round(N_weighted),
    `Prop. (%)` = round(N_weighted / sum(N_weighted) * 100, 1)
  ) %>%
  dplyr::select(strata, N_unweighted, `Prop. (%)`) %>%
  dplyr::rename(
    `N (unweighted)` = N_unweighted,
  )

#Compute outcome stats by stratum (these use survey weights)
cont_tbl <- design_srvyr %>%
  filter(!is.na(drating)) %>% 
  group_by(strata) %>%
  summarize(
    Mean   = as.numeric(survey_mean(drating, vartype = NULL)),
    SD     = as.numeric(survey_sd(drating, vartype = NULL)),
    Min    = as.numeric(survey_quantile(drating, quantiles = 0, vartype = NULL)),
    Q1     = as.numeric(survey_quantile(drating, quantiles = 0.25, vartype = NULL)),
    Median = as.numeric(survey_quantile(drating, quantiles = 0.5, vartype = NULL)),
    Q3     = as.numeric(survey_quantile(drating, quantiles = 0.75, vartype = NULL)),
    Max    = as.numeric(survey_quantile(drating, quantiles = 1, vartype = NULL)),
  ) %>%
  ungroup() %>%
  mutate(
    across(c(Mean, SD, Min, Q1, Median, Q3, Max), ~ round(.x, 2)),
    IQR = round(Q3 - Q1, 2)
  ) %>%
  dplyr::select(strata, Mean, Median, SD, IQR, Min, Max)

#Prepare table
summary_tbl <- freq_tbl %>%
  left_join(cont_tbl, by = "strata")

#Render the table
final_table <- summary_tbl %>%
  gt() %>%
  tab_header(
    title = "2019 Intersectional Strata Sample Characteristics (Survey-Weighted)",
    subtitle = "Weekly Consumed Alcohol Units by Each Stratum"
  ) %>%
  cols_label(
    strata = "Stratum (Sex, Age, SIMD)",
    `N (unweighted)` = "N (Sample)",
    `Prop. (%)` = "Proportion (%)",
    Mean = "Mean",
    Median = "Median",
    SD = "SD",
    IQR = "IQR",
    Min = "Min",
    Max = "Max",
  )
final_table

#=========================================================================================================
#Fitting Model 1
#=========================================================================================================
#Preparing data & log
IMAIHDA_2019 <- IMAIHDA_2019 %>%
  mutate(
    drating     = as.numeric(drating),       
    int19wt     = as.numeric(int19wt),
    Sex         = factor(Sex),
    age_group   = factor(age_group),
    SIMD16_RPa  = factor(SIMD20_RPa),
    strata      = factor(strata)
  )


#Define survey design
design_srvyr <- IMAIHDA_2019 %>%
  as_survey_design(weights = int19wt)

#Fitting the null model
m_null <- glmmTMB(
  drating ~ 1 + (1| Sex:age_group:SIMD20_RPa),
  data    = IMAIHDA_2019,
  weights = int19wt,
  family  = tweedie(),
)

#Extract random intercept
re_null <- ranef(m_null)$cond$`Sex:age_group:SIMD20_RPa`[,1]

#Plot random intercept
par(mfrow = c(1, 2))

hist(
  re_null,
  breaks = 15,
  main = expression(
    paste(
      "2019 Model 1 Random Intercept ",
      italic(u[j]),
      " Distribution"
    )
  ),
  xlab = expression(
    paste(
      italic(u[j]),
      " Value"
    )
  )
)

qqnorm(
  re_null,
  main = "Q-Q Plot"
)
qqline(re_null)

par(mfrow = c(1, 1))

#DHARMA residuals
sim_res_null <- simulateResiduals(m_null, plot = TRUE)

#Check model parameters & ICC
model_parameters(m_null)

icc(m_null)

#Compute key means
sample_mean <- design_srvyr %>%
  summarize(sm = as.numeric(survey_mean(drating, vartype = NULL))) %>%
  pull(sm)

obs_means  <- IMAIHDA_2019 %>%
  group_by(strata) %>%
  summarize(obs_mean = mean(drating, na.rm = TRUE))
grand_mean <- mean(obs_means$obs_mean)

blups     <- ranef(m_null)$strata[,1]
intercept <- fixef(m_null)[1]
pwgm <- as.numeric(fixef(m_null)$cond["(Intercept)"])

key_means_tbl <- tibble(
  `Sample Mean`                        = round(sample_mean,  2),
  `Observed Stratum Mean (Grand Mean)` = round(grand_mean,   2),
  `Predicted Stratum Mean (PWGM)`      = round(pwgm,         2)
)

#Render GT table
key_means_tbl %>%
  gt() %>%
  tab_header(
    title    = "2019 Key Means (Survey-Weighted)",
    subtitle = "Average Weekly Consumed Alcohol Units"
  ) %>%
  cols_label(
    `Sample Mean`                        = "Sample Mean",
    `Observed Stratum Mean (Grand Mean)` = "Grand Mean (across Strata)",
    `Predicted Stratum Mean (PWGM)`      = md("Logged PWGM (Model 1's *β*<sub>0</sub>)")
  )

#Save data for research question 1
RQ_2019 <- IMAIHDA_2019
write.csv(RQ_2019, "RQ_2019.csv", row.names = FALSE)

#=========================================================================================================
#Fitting Model 2
#=========================================================================================================
#Add three explanatory variables as fixed additive/main effects
m_sex  <- glmmTMB(drating ~ Sex        + (1| Sex:age_group:SIMD20_RPa),
                  data = IMAIHDA_2019, weights = int19wt, family  = tweedie())
m_age  <- glmmTMB(drating ~ age_group  + (1| Sex:age_group:SIMD20_RPa),
                  data = IMAIHDA_2019, weights = int19wt, family  = tweedie())
m_simd <- glmmTMB(drating ~ SIMD20_RPa + (1| Sex:age_group:SIMD20_RPa),
                  data = IMAIHDA_2019, weights = int19wt, family  = tweedie())
m_main <- glmmTMB(
  drating ~ Sex + age_group + SIMD20_RPa + (1 | Sex:age_group:SIMD20_RPa),
  data    = IMAIHDA_2019,
  weights = int19wt,
  family  = tweedie()
)

#Variance power check
estimated_var_power <- m_main$fit$par["psi"] #change model name to see variance power
variance_power <- plogis(estimated_var_power) + 1 #Back-transform from log-scale

#Compare AIC
AIC(m_null, m_sex, m_age, m_simd, m_main)

#Compare BIC
BIC(m_null, m_sex, m_age, m_simd, m_main)

#Compute deltas
aic_values <- sapply(list(m_null, m_sex, m_age, m_simd, m_main), AIC)
bic_values <- sapply(list(m_null, m_sex, m_age, m_simd, m_main), BIC)

delta_aic <- aic_values - min(aic_values)
delta_bic <- bic_values - min(bic_values)

#Display
data.frame(
  Model      = c("Null", "Sex", "Age", "SIMD", "Full"),
  AIC        = aic_values,
  ΔAIC       = delta_aic,
  BIC        = bic_values,
  ΔBIC       = delta_bic
)

#Multicollinearity check
check_collinearity(m_main)

#Verify m_sex assumption
#=========================================================================================================
#DHARMA residuals
sim_res_sex <- simulateResiduals(m_sex, plot = TRUE)

#Random intercept normality
re_sex <- ranef(m_sex)$cond$`Sex:age_group:SIMD20_RPa`[,1]

par(mfrow = c(1, 2))

hist(
  re_sex,
  breaks = 15,
  main = expression(
    paste(
      "2019 Model 2 (Partially Adjusted for Sex) Random Intercept ",
      italic(u[j]),
      " Distribution"
    )
  ),
  xlab = expression(
    paste(
      italic(u[j]),
      " Value"
    )
  )
)

qqnorm(
  re_sex,
  main = "Q-Q Plot"
)
qqline(re_sex)

par(mfrow = c(1, 1))

#Verify m_age assumption
#=========================================================================================================
#DHARMA residuals
sim_res_age <- simulateResiduals(m_age, plot = TRUE)

#Random intercept normality
re_age <- ranef(m_age)$cond$`Sex:age_group:SIMD20_RPa`[,1]

par(mfrow = c(1, 2))

hist(
  re_age,
  breaks = 15,
  main = expression(
    paste(
      "2019 Model 2 (Partially Adjusted for Age) Random Intercept ",
      italic(u[j]),
      " Distribution"
    )
  ),
  xlab = expression(
    paste(
      italic(u[j]),
      " Value"
    )
  )
)

qqnorm(
  re_age,
  main = "Q-Q Plot"
)
qqline(re_age)

par(mfrow = c(1, 1))

#Verify m_simd assumption
#=========================================================================================================
#DHARMA residuals
sim_res_simd <- simulateResiduals(m_simd, plot = TRUE)

#Random intercept normality
re_simd <- ranef(m_simd)$cond$`Sex:age_group:SIMD20_RPa`[,1]

par(mfrow = c(1, 2))

hist(
  re_simd,
  breaks = 15,
  main = expression(
    paste(
      "2019 Model 2 (Partially Adjusted for SIMD) Random Intercept ",
      italic(u[j]),
      " Distribution"
    )
  ),
  xlab = expression(
    paste(
      italic(u[j]),
      " Value"
    )
  )
)

qqnorm(
  re_simd,
  main = "Q-Q Plot"
)
qqline(re_simd)

par(mfrow = c(1, 1))

#Verify m_main assumption
#=========================================================================================================
#DHARMA residuals
sim_res_main <- simulateResiduals(m_main, plot = TRUE)

#Random intercept normality
re_main <- ranef(m_main)$cond$`Sex:age_group:SIMD20_RPa`[,1]

par(mfrow = c(1, 2))

hist(
  re_main,
  breaks = 15,
  main = expression(
    paste(
      "2019 Model 2 (Fully Adjusted) Random Intercept ",
      italic(u[j]),
      " Distribution"
    )
  ),
  xlab = expression(
    paste(
      italic(u[j]),
      " Value"
    )
  )
)

qqnorm(
  re_main,
  main = "Q-Q Plot"
)
qqline(re_main)

par(mfrow = c(1, 1))



#Compare regression coefficients
compare_parameters(m_null, m_sex, m_age, m_simd,  m_main)

#Compute VPC (ICC) for separate additive/main effects
icc(m_sex)$ICC_adjusted
icc(m_age)$ICC_adjusted
icc(m_simd)$ICC_adjusted
icc(m_main)$ICC_adjusted

#=========================================================================================================
#Combine Both Models
#=========================================================================================================
#Extract random effect variances from all models
v_null <- get_variance(m_null)
v_sex <- get_variance(m_sex)
v_age <- get_variance(m_age)
v_simd <- get_variance(m_simd)
v_main <- get_variance(m_main)

#PCV from Model 1 to Model 2
(v_null$var.random - v_sex$var.random) / v_null$var.random
(v_null$var.random - v_age$var.random) / v_null$var.random
(v_null$var.random - v_simd$var.random) / v_null$var.random
(v_null$var.random - v_main$var.random) / v_null$var.random

#Predict random intercept variance (additive + interaction) and test for significant differences
predictions <- predict_response(
  m_null, 
  c("Sex", "age_group", "SIMD20_RPa"), #change the variable sequences for different visualisations
  type = "random"
)
plot(predictions)

#Pairwise comparisons between subgroups
test_predictions(predictions)
preds <- test_predictions(predictions)         

#Coerce to a tibble
pred_df <- as_tibble(preds)

#Filter to only significant predictions
sig_pred_df <- pred_df %>%
  filter(conf.low > 0 | conf.high < 0) 

#Inspect & save
glimpse(sig_pred_df)
openxlsx::write.xlsx(sig_pred_df, 
                     file      = "2019 significant pairwise comparisons.xlsx",
                     asTable   = TRUE)

#Parameter estimates
tab_model(m_null, m_main, p.style="stars")

#=========================================================================================================
#Plotting Predicted Mean
#=========================================================================================================
#Building predicted value dataset with 95% CI
predictions_1 <- predict(m_main, se.fit = TRUE, re.form = NULL)
pred_df <- data.frame(
  Predicted_Mean = predictions_1$fit,
  se = predictions_1$se.fit
)

pred_df$Lower95CI <- pred_df$Predicted_Mean - 1.96 * pred_df$se
pred_df$Upper95CI <- pred_df$Predicted_Mean + 1.96 * pred_df$se

#creating ID for the dataset
pred_df <- mutate(pred_df, id=row_number())
IMAIHDA_2019$id <- seq.int(nrow(IMAIHDA_2019))

#Merge raw and the new datasets
IMAIHDA2019_2 <- merge(IMAIHDA_2019, pred_df, by="id")

stratum_level <- IMAIHDA2019_2 %>%
  group_by(Sex, age_group, SIMD20_RPa, strata, Predicted_Mean, Lower95CI, Upper95CI) %>%
  summarise(drating = weighted.mean(drating, w = int19wt, na.rm = TRUE),
            .groups = 'drop')

#Merge raw and the new datasets
stratum_level <- stratum_level %>%
  mutate(rank=rank(Predicted_Mean))

#Plot predicted value table
ggplot(stratum_level, aes(y=Predicted_Mean, x=rank)) +
  geom_point() +
  geom_pointrange(aes(ymin=Lower95CI, ymax=Upper95CI)) +
  ylab("Predicted Mean Units/Week") +
  xlab("Stratum Rank") + 
  ggtitle("2019 Stratum Rank of Average Weekly Consumed Alcohol Units (Survey-Weighted)", subtitle = "Fully-Adjusted Model 2's Stratum Mean Rank with 95% CIs (Logged)") +
  theme_bw()

#Table of 6 highest & 6 lowest
stratum_level <- stratum_level[order(stratum_level$rank),]
head(stratum_level)
tail(stratum_level)

flextable(head(stratum_level)) %>%
  set_caption("2019 Lowest 6 Strata")
flextable(tail(stratum_level)) %>%
  set_caption("2019 Highest 6 Strata")
flextable(stratum_level) %>%
  set_caption("2019 Ranked Stratum Predicted Means (Lowest to Highest)")

#Pairwise comparisons
preds <- ggpredict(
  m_main,
  terms = c("Sex", "age_group", "SIMD20_RPa"),
  type  = "random"    
)

tests <- test_predictions(
  preds,
  p.adjust.method = "bonferroni"
)

#Turn into a data.frame
tests_df <- as.data.frame(tests)

#Keep only significant contrasts (e.g. adjusted‐p < .05)
sig_df <- tests_df %>%
  filter(p.value < 0.05)

#Export
write_xlsx(sig_df, "2019 Model 2 predicted mean significant comparisons.xlsx")

#=========================================================================================================
#Plotting Stratum-Level Residuals
#=========================================================================================================

#Model 1
#=========================================================================================================
#Pull out all the random-effect values 
re_vals <- tidy(
  m_null,
  effects   = "ran_vals",
  component = "cond",
  conf.int  = FALSE 
)

#Keep only the intercepts
re_df <- re_vals %>%
  filter(term == "(Intercept)", group == "Sex:age_group:SIMD20_RPa") %>%
  rename(
    strata   = level,
    estimate = estimate,
    se       = std.error
  ) %>%
  mutate(
    lower = estimate - 1.96 * se,
    upper = estimate + 1.96 * se,
    rank  = rank(estimate)
  )

#Caterpillar plot
ggplot(re_df, aes(x = reorder(strata, estimate), y = estimate)) +
  geom_pointrange(aes(ymin = lower, ymax = upper)) + 
  labs(
    title    = "2019 Model 1 Stratum Rank of Random Intercepts (Survey-Weighted)",
    subtitle = expression(paste("Ranked Model 1's ", italic(u[j]), " with 95% CIs (Logged)")),
    x        = "Stratum Rank",
    y        = expression(paste("Random Intercept ", italic(u[j]), " (Units/Week)"))  
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5), 
    axis.text.x   = element_blank(),  
    axis.ticks.x  = element_blank()   
  )

#Filter for significant strata and create table
significant_strata <- re_df %>%
  mutate(
    z_score = estimate / se,
    p_value = 2 * (1 - pnorm(abs(z_score))),
    significant = p_value < 0.05,
    sig_level = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ ""
    )
  ) %>%
  filter(significant == TRUE) %>%
  arrange(p_value) %>%
  select(strata, estimate, se, lower, upper, z_score, p_value, sig_level)

#Create gt table
significance_table <- significant_strata %>%
  gt() %>%
  tab_header(
    title = "2019 Model 1's Significant Random Intercept by Stratum (Survey-Weighted)",
    subtitle = md("Logged Model 1's *u*<sub>*j*</sub> with *p* < 0.05")
  ) %>%
  cols_label(
    strata = "Stratum",
    estimate = "Estimate",
    se = "SE",
    lower = "95% CI Lower",
    upper = "95% CI Upper",
    z_score = "Z-Score",
    p_value = md("*P*-Value"),
    sig_level = "Significance"
  ) %>%
  fmt_number(
    columns = c(estimate, se, lower, upper, z_score),
    decimals = 3
  ) %>%
  fmt(
    columns = p_value,
    fns = function(x) {
      ifelse(x < 0.001, 
             "<0.001",
             sprintf("%.4f", x))
    }
  ) %>%
  tab_style(
    style = list(
      cell_text(weight = "bold")
    ),
    locations = cells_body(
      columns = sig_level,
      rows = sig_level != ""
    )
  ) %>%
  tab_style(
    style = list(
      cell_fill(color = "#f0f0f0")
    ),
    locations = cells_body(
      rows = p_value < 0.001
    )
  ) %>%
  tab_footnote(
    footnote = md("*** *p* < 0.001, ** *p* < 0.01, * *p* < 0.05"),
    locations = cells_column_labels(columns = sig_level)
  )

#Display the table
significance_table

#Model 2 (Fully Adjusted)
#=========================================================================================================
#Pull out all the random-effect values 
re_vals <- tidy(
  m_main,
  effects   = "ran_vals",
  component = "cond",
  conf.int  = FALSE 
)

#Keep only the intercepts
re_df <- re_vals %>%
  filter(term == "(Intercept)", group == "Sex:age_group:SIMD20_RPa") %>%
  rename(
    strata   = level,
    estimate = estimate,
    se       = std.error
  ) %>%
  mutate(
    lower = estimate - 1.96 * se,
    upper = estimate + 1.96 * se,
    rank  = rank(estimate)
  )

#Caterpillar plot
ggplot(re_df, aes(x = reorder(strata, estimate), y = estimate)) +
  geom_pointrange(aes(ymin = lower, ymax = upper)) + 
  labs(
    title    = "2019 Fully-Adjusted Model 2 Stratum Rank of Random Intercept (Survey-Weighted)",
    subtitle = expression(paste("Ranked Fully-Adjusted Model 2's ", italic(u[j]), " with 95% CIs (Logged)")),
    x        = "Stratum Rank",
    y        = expression(paste("Random Intercept ", italic(u[j]), " (Units/Week)"))  
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5), 
    axis.text.x   = element_blank(),  
    axis.ticks.x  = element_blank()   
  )

#Filter for significant strata and create table
significant_strata <- re_df %>%
  mutate(
    z_score = estimate / se,
    p_value = 2 * (1 - pnorm(abs(z_score))),
    significant = p_value < 0.05,
    sig_level = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ ""
    )
  ) %>%
  filter(significant == TRUE) %>%
  arrange(p_value) %>%
  select(strata, estimate, se, lower, upper, z_score, p_value, sig_level)

#Create gt table
significance_table <- significant_strata %>%
  gt() %>%
  tab_header(
    title = "2019 Model 2's Significant Random Intercept by Stratum (Survey-Weighted)",
    subtitle = md("Logged Model 2's *u*<sub>*j*</sub> with *p* < 0.05")
  ) %>%
  cols_label(
    strata = "Stratum",
    estimate = "Estimate",
    se = "SE",
    lower = "95% CI Lower",
    upper = "95% CI Upper",
    z_score = "Z-Score",
    p_value = md("*P*-Value"),
    sig_level = "Significance"
  ) %>%
  fmt_number(
    columns = c(estimate, se, lower, upper, z_score),
    decimals = 3
  ) %>%
  fmt(
    columns = p_value,
    fns = function(x) {
      ifelse(x < 0.001, 
             "<0.001",
             sprintf("%.4f", x))
    }
  ) %>%
  tab_style(
    style = list(
      cell_text(weight = "bold")
    ),
    locations = cells_body(
      columns = sig_level,
      rows = sig_level != ""
    )
  ) %>%
  tab_style(
    style = list(
      cell_fill(color = "#f0f0f0")
    ),
    locations = cells_body(
      rows = p_value < 0.001
    )
  ) %>%
  tab_footnote(
    footnote = md("*** *p* < 0.001, ** *p* < 0.01, * *p* < 0.05"),
    locations = cells_column_labels(columns = sig_level)
  )

#Display the table
significance_table

#Recreate stratum variable for pairwise comparison
IMAIHDA_2019 <- IMAIHDA_2019 %>%
  mutate(stratum = interaction(Sex, age_group, SIMD20_RPa, sep = "_"))

m_main2 <- glmmTMB(
  drating ~ Sex + age_group + SIMD20_RPa + 
    (1 | stratum),
  data   = IMAIHDA_2019,
  weights = int19wt,
  family = tweedie()
)

#Pairwise comparison
preds_ri <- ggpredict(
  m_main2,
  terms = "stratum",
  type  = "random"    # fixed + random → intercept + u_i
)

tests_ri <- test_predictions(preds_ri, p.adjust.method = "bonferroni")

sig_ri <- as.data.frame(tests_ri) %>%
  filter(p.value < 0.05)

write_xlsx(sig_ri, "2019 stratum interaction pairwise significant comparison.xlsx")


