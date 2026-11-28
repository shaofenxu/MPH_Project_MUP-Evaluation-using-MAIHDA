#=========================================================================================================
#Descriptive Analysis
#Author: 3014533X 
#=========================================================================================================

rm(list=ls())

library(dplyr)
library(haven)
library(Hmisc)
library(gt)
library(webshot2)
library(ggplot2)

setwd("")

#Import data
study_2017data <- read.csv("study_2017data")
study_2019data <- read.csv("study_2019data")

#=========================================================================================================
#Overall Sample Characteristics
#=========================================================================================================

#Summarising Sample Characteristics
sum_2017 <- study_2017data %>%
  summarise(
    N      = n(),
    Mean   = wtd.mean(drating, weights = int17wt, normwt = TRUE),
    Median = wtd.quantile(drating, weights = int17wt, probs = 0.5),
    SD     = sqrt(wtd.var(drating, weights = int17wt, normwt = TRUE)),
    IQR    = diff(wtd.quantile(drating, weights = int17wt, probs = c(0.25, 0.75))),
    Min    = wtd.quantile(drating, weights = int17wt, probs = 0),
    Max    = wtd.quantile(drating, weights = int17wt, probs = 1)
  )

sum_2019 <- study_2019data %>%
  summarise(
    N      = n(),
    Mean   = wtd.mean(drating, weights = int19wt, normwt = TRUE),
    Median = wtd.quantile(drating, weights = int19wt, probs = 0.5),
    SD     = sqrt(wtd.var(drating, weights = int19wt, normwt = TRUE)),
    IQR    = diff(wtd.quantile(drating, weights = int19wt, probs = c(0.25, 0.75))),
    Min    = min(drating, na.rm = TRUE),
    Max    = max(drating, na.rm = TRUE)
  )

#Stacking with Years Added
summary_all <- bind_rows(`2017` = sum_2017,
                         `2019` = sum_2019,
                         .id     = "Year") %>%
  mutate(
    Year = as.character(Year),
    across(c(Mean, Median, SD, IQR, Min, Max), as.double)
  )

#Building the Table
gt_table <- summary_all %>%
  gt() %>%
  tab_header(
    title    = md("**Overall Sample Characteristics (Survey-Weighted)**"),
    subtitle = md("Weekly Consumed Alcohol Units in 2017 & 2019")
  ) %>%
  cols_label(
    Year   = "Year",
    N      = "N",
    Mean   = "Mean",
    Median = "Median",
    SD     = "SD",
    IQR    = "IQR",
    Min    = "Min",
    Max    = "Max"
  ) %>%
  fmt_integer(
    columns = c(N)
  ) %>%
  fmt_number(
    columns = c(Mean, Median, SD, IQR, Min, Max),
    decimals = 2
  ) %>%
  tab_options(
    table.align = "center"
  )

#Displaying and Exporting the Table
gt_table
gtsave(gt_table, "overall_sample_characteristics.pdf")

#=========================================================================================================
#Building Histograms
p2017 <- ggplot(study_2017data, aes(x = drating)) +
  geom_histogram(aes(weight = int17wt),
                 bins = 30,      
                 fill = "skyblue",
                 color = "black") +
  labs(
    title = "Distribution of Weekly Consumed Alcohol Units (Survey-Weighted), 2017",
    x     = "Units/Week",
    y     = "Sample N"
  ) +
  theme_minimal()

p2019 <- ggplot(study_2019data, aes(x = drating)) +
  geom_histogram(aes(weight = int19wt),
                 bins = 30,
                 fill = "lightgreen",
                 color = "black") +
  labs(
    title = "Distribution of Weekly Consumed Alcohol Units (Survey-Weighted), 2019",
    x     = "Units/Week",
    y     = "Sample N"
  ) +
  theme_minimal()

#Displaying and Exporting Histograms
p2017

p2019

ggsave("histogram_drating_2017.png",
       plot  = p2017,
       width = 7, 
       height= 5,
       dpi    = 300)

ggsave("histogram_drating_2019.png",
       plot  = p2019,
       width = 7,
       height= 5,
       dpi    = 300)

#=========================================================================================================
#Stratified Sample Characteristics
#=========================================================================================================
#Corrected weighted summary function
weighted_summary <- function(data, group_var, weight_var) {
  data %>%
    filter(!is.na(drating)) %>%  
    group_by({{ group_var }}) %>%
    summarise(
      N = n(),
      Mean   = wtd.mean(drating, weights = !!sym(weight_var), normwt = TRUE),
      Median = wtd.quantile(drating, weights = !!sym(weight_var), probs = 0.5),
      SD     = sqrt(wtd.var(drating, weights = !!sym(weight_var), normwt = TRUE)),
      IQR    = diff(wtd.quantile(drating, weights = !!sym(weight_var), probs = c(0.25, 0.75))),
      Min    = wtd.quantile(drating, weights = !!sym(weight_var), probs = 0),
      Max    = wtd.quantile(drating, weights = !!sym(weight_var), probs = 1),
      .groups = "drop"
    ) %>%
    mutate(
      across(c(Mean, Median, SD, IQR, Min, Max), ~ round(.x, 2))
    )
}

# Building 2017 Table
#=========================================================================================================
#Get actual sample sizes
total_n_2017 <- nrow(study_2017data)

cat("2017 - Sample size:", total_n_2017, "\n")

#Sex analysis
sex_2017 <- weighted_summary(study_2017data, Sex, "int17wt") %>%
  mutate(
    `Explanatory Variable` = "Sex",
    `Category (Group)` = recode(as.character(Sex), 
                                `1` = "Male", 
                                `2` = "Female")
  )

#Age group analysis
age_2017 <- weighted_summary(study_2017data, age_group, "int17wt") %>%
  mutate(
    `Explanatory Variable` = "Age Group",
    `Category (Group)` = as.character(age_group)
  )

#SIMD analysis
simd_2017 <- weighted_summary(study_2017data, SIMD16_RPa, "int17wt") %>%
  mutate(
    `Explanatory Variable` = "SIMD Quintile",
    `Category (Group)` = recode(as.character(SIMD16_RPa),
                                `1` = "1 (Least Deprived)",
                                `5` = "5 (Most Deprived)",
                                .default = as.character(SIMD16_RPa))
  )

#Combine and calculate proportions
stratified_2017 <- bind_rows(sex_2017, age_2017, simd_2017) %>%
  mutate(
    # Proportions based on sample size
    `Proportion (%)` = round(N / total_n_2017 * 100, 1)
  ) %>%
  dplyr::select(`Explanatory Variable`, `Category (Group)`, N, `Proportion (%)`,
                Mean, Median, SD, IQR, Min, Max) %>%
  group_by(`Explanatory Variable`) %>%
  mutate(`Explanatory Variable` = ifelse(row_number() == 1, `Explanatory Variable`, "")) %>%
  ungroup()

#=========================================================================================================
#Building 2019 Table
#=========================================================================================================
#Get actual sample sizes
total_n_2019 <- nrow(study_2019data)

cat("2019 - Sample size:", total_n_2019, "\n")

#Sex analysis
sex_2019 <- weighted_summary(study_2019data, Sex, "int19wt") %>%
  mutate(
    `Explanatory Variable` = "Sex",
    `Category (Group)` = recode(as.character(Sex), 
                                `1` = "Male", 
                                `2` = "Female")
  )

#Age group analysis
age_2019 <- weighted_summary(study_2019data, age_group, "int19wt") %>%
  mutate(
    `Explanatory Variable` = "Age Group",
    `Category (Group)` = as.character(age_group)
  )

# SIMD analysis
simd_2019 <- weighted_summary(study_2019data, SIMD20_RPa, "int19wt") %>%
  mutate(
    `Explanatory Variable` = "SIMD Quintile",
    `Category (Group)` = recode(as.character(SIMD20_RPa),
                                `1` = "1 (Least Deprived)",
                                `5` = "5 (Most Deprived)",
                                .default = as.character(SIMD20_RPa))
  )

#Combine and calculate proportions
stratified_2019 <- bind_rows(sex_2019, age_2019, simd_2019) %>%
  mutate(
    `Proportion (%)` = round(N / total_n_2019 * 100, 1)
  ) %>%
  dplyr::select(`Explanatory Variable`, `Category (Group)`, N, `Proportion (%)`,
                Mean, Median, SD, IQR, Min, Max) %>%
  group_by(`Explanatory Variable`) %>%
  mutate(`Explanatory Variable` = ifelse(row_number() == 1, `Explanatory Variable`, "")) %>%
  ungroup()

#=========================================================================================================
#Visualising Tables
#=========================================================================================================
#2017 Table
gt_2017 <- stratified_2017 %>%
  gt() %>%
  tab_header(
    title = md("**2017 Stratified Sample Characteristics (Survey-Weighted)**"),
    subtitle = "Weekly Consumed Alcohol Units by Sociodemographic Subgroups"
  ) %>%
  cols_label(
    N = md("N (Sample)")
  ) %>%
  fmt_integer(columns = c(N)) %>%
  fmt_number(
    columns = c(`Proportion (%)`),
    decimals = 1
  ) %>%
  fmt_number(
    columns = c(Mean, Median, SD, IQR, Min, Max),
    decimals = 2
  ) %>%
  tab_options(table.align = "center")

# 2019 Table
gt_2019 <- stratified_2019 %>%
  gt() %>%
  tab_header(
    title = md("**2019 Stratified Sample Characteristics (Survey-Weighted)**"),
    subtitle = "Weekly Consumed Alcohol Units by Sociodemographic Subgroups"
  ) %>%
  cols_label(
    N = md("N (Sample)")
  ) %>%
  fmt_integer(columns = c(N)) %>%
  fmt_number(
    columns = c(`Proportion (%)`),
    decimals = 1
  ) %>%
  fmt_number(
    columns = c(Mean, Median, SD, IQR, Min, Max),
    decimals = 2
  ) %>%
  tab_options(table.align = "center")

gt_2017
gt_2019
