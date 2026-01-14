# -------------------------------------------------------------------------

## Project:	GLP1 effectiveness
## Author:	Josh Silverbeck
## Date:	19.08.2024

## Run analysis scripts


# Load data ---------------------------------------------------------------

setwd("~/glp1_effectiveness/R")
source('constants.R')
source('functions.R')

# Here data is loaded in (using private credentials) to access SQL
# Giving the datasets df_from_sql, df_from_sql_sens1, df_from_sql_sens2, and df_from_sql_nce_sens



# Analyses - per-protocol -------------------------------------------------

# Main analysis
df_main <- pre_processing(df_from_sql)
main <- run_analysis(df_main, control = 'SGLT2s')


# Sensitivity analyses
df_sens1 <- pre_processing(df_from_sql_sens1) # excluded if they dispended DPP-4s in the year prior to recruitment
sens1 <- run_analysis(df_sens1, control = 'SGLT2s')

df_sens2 <- pre_processing(df_from_sql_sens2) # excluded if they dispended insulin in the year prior to recruitment
sens2 <- run_analysis(df_sens2, control = 'SGLT2s')

df_sens3 <- pre_processing(df_from_sql, bmi_censoring = F) # not required to adhere to weight measurement schedule
sens3 <- run_analysis(df_sens3, bmi_censoring = F, control = 'SGLT2s')

sens4 <- run_analysis(df_main, sens4 = T, control = 'SGLT2s') # restricted to concomitant use of both drugs

df_sens5 <- pre_processing(df_from_sql %>% # addition of another GLP1 RA or the alternative treatment class allowed
                             mutate(breaking_protocol_date = breaking_protocol_sens5_date,
                                    censoring_date_per_protocol = censoring_sens5_date_per_protocol,
                                    censoring_period_per_protocol = censoring_sens5_period_per_protocol))
sens5 <- run_analysis(df_sens5, control = 'SGLT2s')

df_sens6 <- pre_processing(df_from_sql %>% # censored if one month passes without fulfilling the first prescription
                             mutate(breaking_protocol_date = breaking_protocol_sens6_date,
                                    censoring_date_per_protocol = censoring_sens6_date_per_protocol,
                                    censoring_period_per_protocol = censoring_sens6_period_per_protocol))
sens6 <- run_analysis(df_sens6, control = 'SGLT2s')

df_sens7 <- pre_processing(df_from_sql %>% # discontinuation defined as occurring 90 days after the expected end of the previous dispensation
                             mutate(breaking_protocol_date = breaking_protocol_sens7_date,
                                    censoring_date_per_protocol = censoring_sens7_date_per_protocol,
                                    censoring_period_per_protocol = censoring_sens7_period_per_protocol))
sens7 <- run_analysis(df_sens7, control = 'SGLT2s')

sens8 <- run_analysis(df_sens8, control = 'SGLT2s') # no trimming of weights


# NCEs
df_nce_dpp4s <- pre_processing(df_from_sql %>% # GLP-1 RAs vs. DPP-4is
                                 mutate(breaking_protocol_date = breaking_protocol_dpp4_date,
                                        censoring_date_per_protocol = censoring_dpp4_date_per_protocol,
                                        censoring_period_per_protocol = censoring_dpp4_period_per_protocol))
nce_dpp4s <- run_analysis(df_nce_dpp4s, control = 'DPP4s')

df_nce_just_metformin <- pre_processing(df_from_sql %>% # GLP-1 RAs vs. no second-line treatment (i.e., just metformin)
                                          mutate(breaking_protocol_date = breaking_protocol_just_metformin_date,
                                                 censoring_date_per_protocol = censoring_just_metformin_date_per_protocol,
                                                 censoring_period_per_protocol = censoring_just_metformin_period_per_protocol))
nce_just_metformin <- run_analysis(df_nce_just_metformin, control = 'just metformin')

df_nce_just_metformin_sens <- pre_processing(df_from_sql_nce_sens %>% # no requirement for elevated BMI/HbA1c at index
                                               mutate(breaking_protocol_date = breaking_protocol_just_metformin_date,
                                                      censoring_date_per_protocol = censoring_just_metformin_date_per_protocol,
                                                      censoring_period_per_protocol = censoring_just_metformin_period_per_protocol))
nce_just_metformin_sens <- run_analysis(df_nce_just_metformin_sens, control = 'just metformin (sens.)')