# -------------------------------------------------------------------------

## Project:	GLP1 effectiveness
## Author:	Josh Silverbeck
## Date:	10.09.2024

## Set constants for other scripts



# Packages ----------------------------------------------------------------
library(cri.utils)
library(data.table)
library(dbplyr)
library(dplyr)
library(ggplot2)
library(stringr)
library(gtsummary)
library(gt)
library(smd)
library(WeightIt)
library(zeallot)
library(splines)
library(plotly)
library(tidyr)
library(survey)
library(lubridate)
library(scales)
library(marginaleffects)
library(purrr)
library(ggpubr)
library(gridtext)
library(readxl)
library(ggtext)
library(pushoverr)
library(EValue)

options(dplyr.summarise.inform = FALSE)
set.seed(123)



# Constants ---------------------------------------------------------------
nboot <- 1000 # default number of bootstrap samples (for CIs)
max_fu_period_for_plots <- 20
length_of_fu_period <- 3


id_variables <- c('teudat_zehut', 'treatment_group', 'drug_name', 'recruitment_date')
follow_up_variables <- c('follow_up_date', 'follow_up_period')
censoring_variables <- c('censoring_date', 'censoring_reason', 'censoring_period')


# Confounders
key_variables <- c('calendar_year0', 'age0', 'sex0', 'ses0', 'sector0', 'sw_extra_insurance0', 
                   'weight0', 'HbA1c0', 'smoking0', 'dm_duration_years0', 
                   'sw_cvd0', 'sw_dyslipidemia0', 'sw_chf0',
                   'n_dietician0', 'visits_doctor0')

t2d_specific_confounders <- c(
  'dm_duration_years0', 'sw_disp_dpp0', 'sw_disp_sglt0', 'gfr0', 'sw_disp_steroids0', 'insulin_use_type0', 'sw_extra_insurance0', 'weight0', 'weight_minus1',
  'dm_duration_years1', 'sw_disp_dpp1', 'sw_disp_sglt1', 'gfr1', 'sw_disp_steroids1', 'insulin_use_type1', 'sw_extra_insurance1', 'weight1'
)


# Get list of relevant drugs per treatment group
relevant_drugs <- data.frame(
  
  treatment_group = c(rep('exposed', 3),# initiation, exposed, GLP1s (Liraglutide/Dulaglutide/Semagultide)
                      rep('unexposed', 2), # initiation, unexposed, SGLT2s (Jardiance/Forxiga)
                      rep('unexposed - DPP4s', 4),  # initiation, unexposed, DPP4s (Januvia/Trajenta/Onglyza/Glavus)
                      rep('unexposed - just metformin', 3),  # initiation, unexposed, just metformin but matched to Liraglutide/Dulaglutide/Semaglutide
                      rep('unexposed - just metformin (sens.)', 3)  # initiation, unexposed, just metformin but matched to Liraglutide/Dulaglutide/Semaglutide
                      ),
                      
  drug_name = c('Liraglutide', 'Dulaglutide', 'Semaglutide', 
                'Jardiance', 'Forxiga', 
                'Januvia', 'Trajenta', 'Onglyza', 'Glavus',
                'Liraglutide', 'Dulaglutide', 'Semaglutide', # unexposed patients, so actually no drug, but matched to these
                'Liraglutide', 'Dulaglutide', 'Semaglutide' # unexposed patients, so actually no drug, but matched to these
                )
)



# Labels ------------------------------------------------------------------

# At baseline
labels_baseline <- c(
  calendar_year0                       = 'Recruitment year',

  age0                                 = 'Age, years',
  sex0                                 = 'Sex',
  ses0                                 = 'Socio-economic score',
  sector0                              = 'Ethnicity',
  sw_extra_insurance0                  = 'Premium insurance',
  periphery0                           = 'Periphery score (out of 10)',

  weight0                              = 'Weight, kg',
  weight_minus1                        = 'Weight a year prior to recruitment, kg',
  HbA1c0                               = 'HbA1c, %',
  HbA1c0_minus1                        = 'HbA1c a year prior to recruitment, %',
  smoking0                             = 'Smoking status',
  framingham0                          = 'Framingham risk score for CVD',
  dm_duration_years0                   = 'Duration of diabetes, years',
  gfr0                                 = 'GFR, mL/min',
  
  sw_cvd0                              = 'CVD',
  sw_cva0                              = 'CVA',
  sw_dyslipidemia0                     = 'Dyslipidemia',
  sw_chf0                              = 'CHF',
  sw_copd0                             = 'COPD',
  sw_asthma0                           = 'Asthma',
  
  sw_disp_orlistat0                    = 'Use of Orlistat',
  sw_disp_dpp0                         = 'Use of DPP-4is',
  sw_disp_sglt0                        = 'Use of SGLT-2is',
  sw_disp_steroids0                    = 'Use of steroids that affect diabetes',
  insulin_use_type0                    = 'Use of insulin',
  
  n_dietician0                         = 'Visits to a dietician (in last year)',
  n_dietician_category0                = 'Visit to a dietician (binary, in last year)',
  visits_doctor0                       = 'Visits to a community doctor (in last year)',
  n_lab_tests0                         = 'Laboratory tests (in last year)',
  n_hosp_days0                         = 'Days in hospital (in last year)',
  flu_vaccines0                        = 'Influenza vaccination (in last year)'
)

# At follow-up
labels_follow_up <- c(
  calendar_year1                       = 'Follow-up calendar year',

  age1                                 = 'Age',
  ses1                                 = 'Socio-economic score',
  sw_extra_insurance1                  = 'Premium insurance',
  periphery1                           = 'Periphery score',
  
  weight1                              = 'Weight at follow-up, kg',
  bmi_freq1                            = 'Frequency of weight measurements',
  HbA1c1                               = 'HbA1c at follow-up, %',
  smoking1                             = 'Smoking status',
  framingham1                          = 'Framingham risk score for CVD',
  dm_duration_years1                   = 'Duration of diabetes, years',
  gfr1                                 = 'GFR, mL/min',
  
  sw_cvd1                              = 'CVD',
  sw_cva1                              = 'CVA',
  sw_dyslipidemia1                     = 'Dyslipidemia',
  sw_chf1                              = 'CHF',
  sw_copd1                             = 'COPD',
  sw_asthma1                           = 'Asthma',
  
  sw_disp_orlistat1                    = 'Use of Orlistat',
  sw_disp_dpp1                         = 'Use of DPP-4is',
  sw_disp_sglt1                        = 'Use of SGLT-2is',
  sw_disp_steroids1                    = 'Use of steroids that affect diabetes',
  insulin_use_type1                    = 'Use of insulin',
  
  n_dietician1                         = 'Visits to a dietician (in last year)',
  visits_doctor1                       = 'Visits to a community doctor (in last year)',
  n_lab_tests1                         = 'Laboratory tests (in last year)',
  n_hosp_days1                         = 'Days in hospital (in last year)',
  flu_vaccines1                        = 'Influenza vaccination (in last year)'
  )

# Labels dataframe
labels_df <- data.frame(colnames = c(names(labels_baseline), names(labels_follow_up)),
                        confounder = c(labels_baseline, labels_follow_up))
