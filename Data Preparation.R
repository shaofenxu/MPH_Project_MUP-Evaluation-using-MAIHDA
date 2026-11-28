#=========================================================================================================
#Data Preparation
#Author: 3014533X 
#=========================================================================================================

rm(list=ls())

library(dplyr)
library(haven)

setwd("")

#Import data
shes_17i_archive_v1 <- read_dta("shes_17i_archive_v1.dta")
shes19i_eul <- read_dta("shes19i_eul.dta")

#=========================================================================================================
#Data Cleaning
update1_2017 <- shes_17i_archive_v1 %>% filter(age >= 16)
update1_2019 <- shes19i_eul %>% filter(age >= 16)
update2_2017 <- shes_17i_archive_v1 %>% filter(drating >= 0)
update2_2019 <- shes19i_eul %>% filter(drating >= 0)

#=========================================================================================================
#Defining Age Groups
age_breaks <- c(15, 24, 34, 44, 54, 64, 74, Inf)
age_labels <- c("16-24", "25-34", "35-44", "45-54", "55-64", "65-74", "75+")

#Age Group Classification
update3_2017 <- update2_2017 %>%
  mutate(age_group = cut(age, breaks = age_breaks, labels = age_labels, right = TRUE))

update3_2019 <- update2_2019 %>%
  mutate(age_group = cut(age, breaks = age_breaks, labels = age_labels, right = TRUE))

#Labeling Age Group Variable
attributes(update3_2017$age_group)$label <- "Age group of respondent"
attributes(update3_2019$age_group)$label <- "Age group of respondent"

#=========================================================================================================
#Subsets of Study Variables
study_2017data <- update3_2017 %>% select(drating, Sex, age_group, SIMD16_RPa, int17wt)
study_2019data <- update3_2019 %>% select(drating, Sex, age_group, SIMD20_RPa, int19wt)

#=========================================================================================================
#Data Exporting
write.csv(study_2017data, "study_2017data.csv", row.names = FALSE)
write.csv(study_2019data, "study_2019data.csv", row.names = FALSE)
save(study_2017data, study_2019data, file = "Study_Weighted.RData")
