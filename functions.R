# -------------------------------------------------------------------------

## Project:	GLP1 effectiveness
## Author:	Josh Silverbeck
## Date:	10.09.2024

## Set functions for other scripts



# Pre-processing ----------------------------------------------------------
pre_processing <- function(df, analysis_type = 'per_protocol', bmi_censoring = T) {
  # Perform various preprocessing steps
  
  
  # (1) Filter to relevant drugs
  df <- df %>% merge(relevant_drugs, by = c('treatment_group', 'stratum', 'drug_name'))
  df$drug_name <- ifelse(df$drug_name %in% c('Jardiance', 'Forxiga'), 'SGLT2s', df$drug_name)
  df$drug_name <- ifelse(df$drug_name %in% c('Januvia', 'Trajenta', 'Onglyza', 'Glavus'), 'DPP4s', df$drug_name)
  
  
  # (2) Filter dataframe to non-censored rows, based on analysis_type and bmi_censoring
  # BMI censoring period should be NA when the date is NA (rather than 1)
  df$censoring_period_bmi <- ifelse(is.na(df$censoring_date_bmi), NA, df$censoring_period_bmi)
  
  df$censoring_date <- pmin(df[[paste0('censoring_date_', analysis_type)]],
                            if (bmi_censoring) df$censoring_date_bmi else Inf, 
                            na.rm = T)
  df$censoring_period <- pmin(df[[paste0('censoring_period_', analysis_type)]],
                              if (bmi_censoring) df$censoring_date_bmi else Inf, 
                              na.rm = T)
  df$censoring_reason <- ifelse(bmi_censoring & ! is.na(df$censoring_date_bmi) & df$censoring_date_bmi <= df[[paste0('censoring_date_', analysis_type)]],
                                df[[paste0('censoring_reason_', analysis_type)]],
                                'Lack of BMI adherence')
  
  df <- df %>% filter(follow_up_period <= censoring_period)
  
  
  # (3) Change censoring period variables into indicators for if period contains censoring
  df$censoring_period <- ifelse(df$censoring_period == df$follow_up_period, 1, 0)
  df$censoring_period_bmi <- ifelse(df$censoring_reason == 'Lack of BMI adherence', 0, df$censoring_period)
  df$censoring_period_per_protocol <- ifelse(df$censoring_reason == 'breaking_protocol', 0, df$censoring_period)
  
  
  # (4) Order dataframe rows
  df <- df %>% arrange(treatment_group, stratum, drug_name, teudat_zehut, follow_up_period)
  
  
  # (5) Change column types  
  df$stratum                        <- factor(df$stratum, levels = c('T2D', 'no diabetes'), labels = c('T2D', 'No diabetes'))
  df$drug_name                      <- factor(df$drug_name)
  df$recruitment_date               <- as.Date(df$recruitment_date)
  df$follow_up_date                 <- as.Date(df$follow_up_date)
  
  df$sector0                        <- factor(df$sector0, c('General', 'Arab', 'Haredi', 'Other'), 1:4)
  df$sex0                           <- factor(df$sex0, levels = c('M', 'F'), labels = 1:0)
  df$sw_extra_insurance0            <- factor(df$sw_extra_insurance0, levels = c(F, T), labels = 0:1)
  df$steps_per_day0                 <- as.numeric(df$steps_per_day0)
  
  df$sex1                           <- factor(df$sex1, levels = c('M', 'F'), labels = c('Male', 'Female'))
  df$sw_extra_insurance1            <- factor(df$sw_extra_insurance1, levels = c(F, T), labels = 0:1)
  df$steps_per_day1                 <- as.numeric(df$steps_per_day1)
  
  df <- df %>% 
    mutate(across(c(starts_with('sw_'), 'ses0', 'ses1', 'smoking0', 'smoking1',
                    'insulin_use_type0', 'insulin_use_type1', 'flu_vaccines0', 'flu_vaccines1'), 
                  as.factor))
  
  
  # (6) Feature engineering
  df$n_dietician_category0          <- ifelse(df$n_dietician0 > 0, 1, 0)
  # df$bmi_change0                    <- 100 * (df$bmi0 - df$bmi_minus1)/df$bmi_minus1 # no diabetes only
  df$follow_up_period_squared       <- df$follow_up_period ** 2
  df$outcome_HbA1c[df$outcome_HbA1c == 0] <- NA # 0 is not a valid result
  
  
  return(df)
}


choose_analysis <- function(df, drug, control = 'SGLT2s') {
  # Filter dataset to the relevant patients and select relevant confounders
  
  
  # Study dates depend on the exact drug used
  if (drug == 'Liraglutide') {df <- df %>% filter(drug_name %in% c(drug, control), recruitment_date <= '2021-12-31', recruitment_date >= '2015-03-01')}
  if (drug == 'Dulaglutide') {df <- df %>% filter(drug_name %in% c(drug, control), recruitment_date >= '2016-04-01')}
  if (drug == 'Semaglutide') {df <- df %>% filter(drug_name %in% c(drug, control), recruitment_date >= '2021-05-01')}
  
  
  # Define confounder lists
  confounders0 <- names(labels_baseline)
  confounders1 <- c('sex0', 'sector0', 'weight0', 'HbA1c0', names(labels_follow_up), 'follow_up_period', 'follow_up_period_squared')
  
  
  # Filter according to the control group (SGLT2s or DPP4s or just_metformin)
  if (control == 'SGLT2s') {
    # Must have no prior SGLT2 use (sw_eligible_sglt2 = 1) and no contraindication to SGLT2s (sw_sglt2_contraindication = 0)
    df <- df %>% filter(sw_eligible_sglt2 == 1, sw_sglt2_contraindication == 0, treatment_group %in% c('exposed', 'unexposed')) # must be eligible for the study with this control group
    df$treatment_group <- factor(df$treatment_group, levels = c('exposed', 'unexposed'), labels = c(1, 0))
    
    confounders0 <- setdiff(confounders0, 'sw_disp_sglt0')
    confounders1 <- setdiff(confounders1, 'sw_disp_sglt1')
  }
  
  if (control == 'DPP4s') {
    # Likewise for DPP4s
    df <- df %>% filter(sw_eligible_dpp4 == 1, treatment_group %in% c('exposed', 'unexposed - DPP4s'))
    df$treatment_group <- factor(df$treatment_group, levels = c('exposed', 'unexposed - DPP4s'), labels = c(1, 0))
    df <- df %>% filter(recruitment_date <= '2022-12-31')
    
    confounders0 <- setdiff(confounders0, 'sw_disp_dpp0')
    confounders1 <- setdiff(confounders1, 'sw_disp_dpp1')
  }
  
  if (control %in% c('just metformin', 'just metformin (sens.)')) {
    df <- df %>% filter((sw_matched == 1 & treatment_group == 'exposed') | treatment_group == 'unexposed - just metformin')
    df$treatment_group <- factor(df$treatment_group, levels = c('exposed', 'unexposed - just metformin'), labels = c(1, 0))
    df$drug_name <- ifelse(df$treatment_group == 0, 'No second-line drug', as.character(df$drug_name)) # matched patients in unexposed group are on no drug
    
    confounders0 <- setdiff(confounders0, c('sw_disp_sglt0', 'sw_disp_dpp0'))
    confounders1 <- setdiff(confounders1, c('sw_disp_sglt0', 'sw_disp_dpp1'))
  }
  
  
  return(list(df = df, confounders0 = confounders0, confounders1 = confounders1))
}



# Helper functions --------------------------------------------------------
get_fu_love_plot_data <- function(df, confounder_list, fu_time) {
  # Get SMDs over follow-up between censored/weighted and uncensored/unweighted populations
  
  
  # Get love plot data at the given follow-up period
  df <- df %>% filter(follow_up_period == fu_time)
  weights <- df$temp.sw1
  
  
  # Get a matrix with just the confounders
  df_confounders <- df %>% select(confounder_list) %>% as.matrix()
  mode(df_confounders) <- 'double'
  
  
  # Calculate mean and variance of censored & weighted population
  means1 <- colSums(df_confounders[df$censoring_period == 0, , drop = FALSE] * weights[df$censoring_period == 0], na.rm = T)/sum(weights[df$censoring_period == 0])
  var1 <- colSums(t(t(df_confounders[df$censoring_period == 0,, drop = FALSE]) - means1)^2 * weights[df$censoring_period == 0], na.rm = T)/sum(weights[df$censoring_period == 0])
  
  
  # Calculate mean and variance of uncensored & unweighted population
  means0 <- colSums(df_confounders, na.rm = T)/nrow(df)
  var0 <- colSums(t(t(df_confounders) - means0)^2, na.rm = T)/nrow(df)
  
  
  # Calculate SMDs
  smd <- (means1 - means0)/sqrt((var1 + var0)/2)
  smd <- data.frame(colnames = colnames(df_confounders), smd = smd)
  rownames(smd) <- c()
  smd <- labels_df %>% merge(smd, by = 'colnames')
  smd$confounder <- factor(smd$confounder, levels = rev(unique(labels_df$confounder)))
  
  
  # Add number of patients
  smd$n <- nrow(df_confounders)
  
  
  return(smd)
}


get_outcome_models <- function(df, outcome_name, bootstrap_number) {
  # Build outcome model for the chosen outcome
  
  
  # Choose outcome
  df$baseline <- df[[paste0(outcome_name, '0')]]
  df <- df %>% rename(outcome = paste0('outcome_', outcome_name)) %>%
    mutate(relative_outcome_change = (outcome - baseline) / baseline,
           absolute_outcome_change = outcome - baseline,
           follow_up_period = follow_up_period + 1) # shift so that follow-up period 0 reflects weight data from months -3 to 0
  
  
  # Model outcome in the time before initiation, for reference
  glm_model1 <- glm(outcome ~ treatment_group * ns(follow_up_period, df = 4),
                    weights = filter(df, follow_up_period <= 0)$sw,
                    data = filter(df, follow_up_period <= 0),
                    family = gaussian(link = 'log'))
    
  
  # Model outcome in the time after initiation (use a separate model because treatment has now started)
  glm_model2 <- glm(outcome ~ treatment_group * ns(follow_up_period, df = 4),
                    weights = filter(df, follow_up_period >= 0)$sw,
                    data = filter(df, follow_up_period >= 0),
                    family = gaussian(link = 'log'))
    
  
  # Marginalise using the popn means for weight and HbA1c at each time-point
  popn_means <- df %>%
    group_by(follow_up_period) %>%
    summarise(weight0 = sum(weight0 * sw, na.rm = T) / sum(sw * ! is.na(weight0)),
              HbA1c0 = sum(HbA1c0 * sw, na.rm = T) / sum(sw * ! is.na(HbA1c0))) %>%
    ungroup()
    
    
  # Compute predictions
  results.i <- df %>%
    group_by(follow_up_period, treatment_group) %>%
    summarise(baseline = sum(baseline * sw, na.rm = T) / sum(sw * ! is.na(baseline))) %>%
    ungroup() %>%
    mutate(bootstrap = bootstrap_number) %>%
    left_join(popn_means, by = 'follow_up_period')
  
  pred1 <- predict(glm_model1, newdata = results.i, type = 'response')
  pred2 <- predict(glm_model2, newdata = results.i, type = 'response')
  
  results.i <- results.i %>%
    mutate(estimate = case_when(
      follow_up_period < 0 ~ pred1,
      follow_up_period >= 0 ~ pred2
    )) %>%
    ungroup()
  
  
  # Get relative and absolute estimates of the change in the chosen outcome
  results.i <- results.i %>%
    mutate(relative_estimate = (estimate - baseline) / baseline,
           absolute_estimate = estimate - baseline)
  
  
  return(list(results.i = results.i, model = tidy(glm_model2$coefficients)))
}


get_outcome_plots <- function(results_df, drug, control, outcome_name) {
  # Plot change in the chosen outcome over time
  
  
  # List of drug names for the plots
  drug_names <- list(exposed = drug,
                     unexposed = case_when((control == 'just metformin' | control == 'just metformin (sens.)') ~ 'No second-line treatment',
                                            T ~ control))
  
  
  # Plot relative results - first, prepare data and CIs:
  relative_results_plot <- results_df %>%
    filter(bootstrap > 0,
           follow_up_period <= max_fu_period_for_plots) %>%
    group_by(follow_up_period, treatment_group) %>%
    summarise(
      ci_lower = quantile(relative_estimate * 100, 0.025, na.rm = T),
      ci_upper = quantile(relative_estimate * 100, 0.975, na.rm = T)
    ) %>%
    merge(filter(results_df, bootstrap == 0, follow_up_period <= max_fu_period_for_plots) %>% select(-bootstrap), by = c('follow_up_period', 'treatment_group')) %>%
    mutate(treatment_group = factor(treatment_group, 0:1, c('Unexposed', 'Exposed'))) %>%
    
    # Plot
    ggplot(aes(x = length_of_fu_period * follow_up_period / 12, y = relative_estimate * 100, color = treatment_group)) +
    geom_point() +
    geom_line() +
    geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper, fill = treatment_group), color = NA, alpha = 0.2) +
    
    # Colours
    scale_color_manual(values = c('Exposed' = '#2A52BD', 'Unexposed' = '#C23B01')) +
    scale_fill_manual(values = c('Exposed' = '#2A52BD', 'Unexposed' = '#C23B01'),
                      labels = c('Exposed' = drug_names$exposed, 'Unexposed' = drug_names$unexposed)) +
    
    # Axes
    coord_cartesian(xlim = c(ifelse(study == 'initiation', -2, 0), length_of_fu_period * max_fu_period_for_plots / 12)) +
    scale_x_continuous(breaks = ifelse(study == 'initiation', -2, 0):(length_of_fu_period * max_fu_period_for_plots / 12)) +
    labs(x = 'Follow-up year', y = paste0(outcome_name, ' - relative change from ', baseline, ' (%)'), fill = 'Type') +
    guides(color = 'none')
  
  
  # Plot absolute results - first, prepare data and CIs:
  absolute_results_plot <- results_df %>%
    filter(bootstrap > 0, follow_up_period <= max_fu_period_for_plots) %>%
    group_by(follow_up_period, treatment_group) %>%
    summarise(
      ci_lower = quantile(absolute_estimate, 0.025, na.rm = T),
      ci_upper = quantile(absolute_estimate, 0.975, na.rm = T)
    ) %>%
    merge(filter(results_df, bootstrap == 0, follow_up_period <= max_fu_period_for_plots) %>% select(-bootstrap), by = c('follow_up_period', 'treatment_group')) %>%
    mutate(treatment_group = factor(treatment_group, 0:1, c('Unexposed', 'Exposed'))) %>%
    
    # Plot
    ggplot(aes(x = length_of_fu_period * follow_up_period / 12, y = absolute_estimate, color = treatment_group)) +
    geom_point() +
    geom_line() +
    geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper, fill = treatment_group), color = NA, alpha = 0.2) +
    
    # Colours
    scale_color_manual(values = c('Exposed' = '#2A52BD', 'Unexposed' = '#C23B01')) +
    scale_fill_manual(values = c('Exposed' = '#2A52BD', 'Unexposed' = '#C23B01'),
                      labels = c('Exposed' = drug_names$exposed, 'Unexposed' = drug_names$unexposed)) +
    # Axes
    coord_cartesian(xlim = c(ifelse(study == 'initiation', -2, 0), length_of_fu_period * max_fu_period_for_plots / 12)) +
    scale_x_continuous(breaks = seq(ifelse(study == 'initiation', -2, 0), (length_of_fu_period * max_fu_period_for_plots / 12), ifelse(study == 'initiation', 1, 0.25))) +
    labs(x = 'Follow-up year', y = paste0(outcome_name, ' - absolute change from ', baseline), fill = 'Type') +
    guides(color = 'none')
  
  
  return(list(relative_results_plot = relative_results_plot, absolute_results_plot = absolute_results_plot))
}


create_diffs_df <- function(results_df, outcome_name) {
  # Calculate differences from the provided estimates in each treatment group
  
  
  # Calculate the point estimate of the difference between groups
  point_estimates <- inner_join(
    results_df %>% filter(bootstrap == 0, treatment_group == 0), # take 0th bootstrap (i.e., no resampling)
    results_df %>% filter(bootstrap == 0, treatment_group == 1),
    by = 'follow_up_period', suffix = c('_0', '_1')
  ) %>%
    mutate(rel_diff = relative_estimate_1 - relative_estimate_0,
           abs_diff = absolute_estimate_1 - absolute_estimate_0) %>%
    select(follow_up_period, rel_diff, abs_diff)
  
  
  # Add CIs
  boot_diffs <- inner_join(
    results_df %>% filter(bootstrap != 0, treatment_group == 0),
    results_df %>% filter(bootstrap != 0, treatment_group == 1),
    by = c('bootstrap', 'follow_up_period'), suffix = c('_0', '_1')
  ) %>%
    mutate(rel_diff = relative_estimate_1 - relative_estimate_0,
           abs_diff = absolute_estimate_1 - absolute_estimate_0)
  
  cis <- boot_diffs %>%
    group_by(follow_up_period) %>%
    summarise(
      ci_lower.rel = quantile(rel_diff, 0.025, na.rm = T),
      ci_upper.rel = quantile(rel_diff, 0.975, na.rm = T),
      ci_lower.abs = quantile(abs_diff, 0.025, na.rm = T),
      ci_upper.abs = quantile(abs_diff, 0.975, na.rm = T)
    )
  
  
  # Results
  result <- left_join(point_estimates, cis, by = 'follow_up_period') %>% mutate(outcome = outcome_name)
  return(result)
}



# Main analysis functions -------------------------------------------------
bootstrap_fn_ipcw <- function(choose_analysis_fn_outcome,  
                              analysis_type = 'per_protocol', bmi_censoring = T, sens8 = F,
                              drug, control = 'SGLT2s',
                              num.boot = nboot) {
  # Performs analysis for the chosen GLP1 agonist and control
  
  
  # Get data
  c(df, confounders0, confounders1) %<-% choose_analysis_fn_outcome
  
  
  # Prepare bootstrapping info
  set.seed(943754)
  seed <- floor(runif(num.boot + 1) * 10^8)
  tz_exposure_pairs <- unique(df[,c('teudat_zehut', 'treatment_group')]) # will sample from IDs in each treatment group
  
  
  # Create empty datasets that will eventually store the results from the bootstrapped samples
  smd0 <- data.frame(bootstrap = integer(), smd = double(), confounder = character())
  smd1 <- data.frame(colnames = character(), confounder = character(), smd = double(), n = double(), follow_up_period = double())
  weights_df <- data.frame(teudat_zehut = double(), treatment_group = character(), sw0 = double())
  
  results_bmi <- data.frame(bootstrap = integer(), follow_up_period = integer(), treatment_group = character(), estimate = double())
  results_weight <- data.frame(bootstrap = integer(), follow_up_period = integer(), treatment_group = character(), estimate = double())
  results_HbA1c <- data.frame(bootstrap = integer(), follow_up_period = integer(), treatment_group = character(), estimate = double())
  
  models <- list(ipw_baseline = NULL, ipw_protocol = NULL, ipw_bmi = NULL, outcome_weight = NULL, outcome_HbA1c = NULL)
  
  
  # Bootstrap loop
  suppressWarnings(for (i in 0:num.boot) {
    tryCatch({
      # Status update
      if (i %% 10 == 0) {cat('\nStarting bootstrap sample', i, 'out of', num.boot)}
      
      
      # Set the seed for this bootstrap sample
      set.seed(seed[i+1])
      
      
      # For i = 0, get the estimate in the original sample
      if (i == 0) {
        boot.data <- data.table(df)
        boot.data[, boot.id := 1:.N]
      }
      
      # For i > 0, create bootstrap sample
      else {
        # Sample IDs in each treatment group
        boot.data <- data.table(sample(tz_exposure_pairs[sample(nrow(tz_exposure_pairs), replace = T),]))
        boot.data[, boot.id := 1:.N]
        
        # Merge IDs with original data
        boot.data <- merge(boot.data, df, by = c('teudat_zehut', 'treatment_group'), all.x = T)
      }
      
      
      # Weighting model for the assignment of treatment
      formula0 <- as.formula(paste( "treatment_group ~ ", paste(confounders0, collapse="+")))
      W.baseline <- weightit(formula = formula0,
                             data = filter(boot.data, follow_up_period == 0),
                             estimand = 'ATE', method = 'glm',
                             stabilize = T,
                             include.obj = T)
      
      
      # Add weights back into bootstrapped dataset
      boot.data <- boot.data %>% 
        mutate(sw0 = ifelse(follow_up_period == 0, W.baseline$weights, NA)) %>%
        group_by(across(id_variables)) %>%
        tidyr::fill(sw0, .direction = 'downup') %>%
        ungroup()
      
      
      # Save weights and model in bootstrap 0
      if (i == 0) {
        weights_df <- rbind(weights_df, boot.data %>% select(teudat_zehut, treatment_group, sw0) %>% distinct())
        models$ipw_baseline <- W.baseline$obj
      }
      
      
      # Record balance of baseline confounders
      df_confounders0 <- as.matrix(W.baseline$covs)
      mode(df_confounders0) <- 'double'
      
      means0.exposed.weighted <- colSums(df_confounders0[W.baseline$treat == 1,] * W.baseline$weights[W.baseline$treat == 1], na.rm = T)/sum(W.baseline$weights[W.baseline$treat == 1])
      var0.exposed.weighted <- colSums(t(t(df_confounders0[W.baseline$treat == 1,]) - means0.exposed.weighted)^2 * W.baseline$weights[W.baseline$treat == 1], na.rm = T)/sum(W.baseline$weights[W.baseline$treat == 1])
      means0.unexposed.weighted <- colSums(df_confounders0[W.baseline$treat == 0,] * W.baseline$weights[W.baseline$treat == 0], na.rm = T)/sum(W.baseline$weights[W.baseline$treat == 0])
      var0.unexposed.weighted <- colSums(t(t(df_confounders0[W.baseline$treat == 0,]) - means0.unexposed.weighted)^2 * W.baseline$weights[W.baseline$treat == 0], na.rm = T)/sum(W.baseline$weights[W.baseline$treat == 0])
      
      means0.exposed.unweighted <- colSums(df_confounders0[W.baseline$treat == 1,], na.rm = T)/sum(W.baseline$treat == 1)
      var0.exposed.unweighted <- colSums(t(t(df_confounders0[W.baseline$treat == 1,]) - means0.exposed.unweighted)^2, na.rm = T)/sum(W.baseline$treat == 1)
      means0.unexposed.unweighted <- colSums(df_confounders0[W.baseline$treat == 0,], na.rm = T)/sum(W.baseline$treat == 0)
      var0.unexposed.unweighted <- colSums(t(t(df_confounders0[W.baseline$treat == 0,]) - means0.unexposed.unweighted)^2, na.rm = T)/sum(W.baseline$treat == 0)
      
      smd0.i <- data.frame(
        bootstrap = i,
        colnames = colnames(df_confounders0),
        smd.weighted = (means0.exposed.weighted - means0.unexposed.weighted)/sqrt((var0.exposed.weighted + var0.unexposed.weighted)/2),
        smd.unweighted = (means0.exposed.unweighted - means0.unexposed.unweighted)/sqrt((var0.exposed.unweighted + var0.unexposed.unweighted)/2)) %>%
        merge(labels_df, by = 'colnames') %>%
        mutate(confounder = factor(confounder, levels = rev(unique(labels_df$confounder)))) %>%
        select(-colnames)
      
      
      # Weighting model for censoring due to lack of adherence to BMI measurement schedule
      if (bmi_censoring) {
        try({
          formula1.bmi <- as.formula(paste( "censoring_period_bmi ~ ", paste(confounders1, collapse="+")))
          W.fu.bmi <- weightit(formula = formula1.bmi,
                               data = filter(boot.data, follow_up_period > 0 & sw_possible_bmi_censoring1 == 1),
                               by = 'treatment_group',
                               estimand = 'ATE', method = 'glm',
                               stabilize = ~ follow_up_period + follow_up_period_squared,
                               include.obj = T)
          
          # Add weights back into bootstrapped dataset (default weight = 1, if censoring is not possible)
          boot.data <- boot.data %>% 
            mutate(temp.sw1.bmi = ifelse(follow_up_period > 0 & sw_possible_bmi_censoring1 == 1, W.fu.bmi$weights, 1))
          
          # Save model in bootstrap 0
          if (i == 0) {
            models$ipw_bmi <- W.fu.bmi$obj
          }
        }, silent = T)
      }
      
      boot.data <- boot.data %>% mutate(temp.sw1.bmi = ifelse('temp.sw1.bmi' %in% names(boot.data), temp.sw1.bmi, 1))
      
      
      # Weighting model for censoring due to breaking protocol
      if (analysis_type == 'per_protocol') {
        formula1.protocol <- as.formula(paste( "censoring_period_per_protocol ~ ", paste(confounders1, collapse="+")))
        W.fu.protocol <- weightit(formula = formula1.protocol,
                                  data = filter(boot.data, follow_up_period > 0),
                                  by = 'treatment_group',
                                  estimand = 'ATE', method = 'glm',
                                  stabilize = ~ follow_up_period + follow_up_period_squared,
                                  include.obj = T)
        
        # Add weights back into bootstrapped dataset (default weight = 1, if censoring is not possible)
        boot.data <- boot.data %>% 
          mutate(temp.sw1.protocol = ifelse(follow_up_period > 0, W.fu.protocol$weights, 1))
        
        # Save model in bootstrap 0
        if (i == 0) {
          models$ipw_protocol <- W.fu.protocol$obj
        }
        
      } else {boot.data$temp.sw1.protocol <- 1}
      
      
      # Take the cum. product of the temp. f/u weights for each patient
      boot.data <- boot.data %>% 
        group_by(across(id_variables)) %>%
        mutate(temp.sw1 = temp.sw1.bmi * temp.sw1.protocol,
               sw1.bmi = cumprod(temp.sw1.bmi),
               sw1.protocol = cumprod(temp.sw1.protocol),
               sw1 = sw1.bmi * sw1.protocol) %>%
        ungroup()
      
      # Calculate the final weights
      boot.data$sw <- ifelse(boot.data$censoring_period == 1, 0, boot.data$sw0 * boot.data$sw1)
      
      # Truncate extreme weights
      if (sens8 == F) {boot.data <- boot.data %>% mutate(sw = ifelse(sw <= quantile(boot.data$sw, probs = 0.995), sw, quantile(boot.data$sw, probs = 0.995)))}
      
      
      # Record balance of follow-up weights (for the original sample only)
      if (i == 0) {
        periods_with_censoring <- boot.data %>% 
          group_by(follow_up_period) %>%
          summarise(censoring = sum(censoring_period)) %>%
          filter(censoring >= 1)
        
        smd1.i <- get_fu_love_plot_data(filter(boot.data, follow_up_period %in% periods_with_censoring$follow_up_period), confounders1, 1)
        smd1.i$follow_up_period <- 1
        for (j in periods_with_censoring$follow_up_period[periods_with_censoring$follow_up_period != 1]) {
          smd1.ij <- get_fu_love_plot_data(filter(boot.data, follow_up_period %in% periods_with_censoring$follow_up_period), confounders1, j)
          smd1.ij$follow_up_period <- j
          smd1.i <- rbind(smd1.i, smd1.ij)
        }
      } else {smd1.i <- data.frame(colnames = character(), confounder = character(), smd = double(), n = double(), follow_up_period = double())}
      
      
      # Get outcome models
      results_bmi.i <- get_outcome_models(boot.data, outcome_name = 'bmi', bootstrap_number = i)
      results_weight.i <- get_outcome_models(boot.data, outcome_name = 'weight', bootstrap_number = i)
      results_HbA1c.i <- get_outcome_models(boot.data, outcome_name = 'HbA1c', bootstrap_number = i)
      
      if (i == 0) {
        models$outcome_weight = results_weight.i$model
        models$outcome_HbA1c = results_HbA1c.i$model
        }
      
      
      # Save results
      smd0 <- rbind(smd0, smd0.i)
      smd1 <- rbind(smd1, smd1.i)
      results_bmi <- rbind(results_bmi, results_bmi.i$results.i)
      results_weight <- rbind(results_weight, results_weight.i$results.i)
      results_HbA1c <- rbind(results_HbA1c, results_HbA1c.i$results.i)
      
      
    }, error = function(e){cat("\nError in bootstrap", i, 'with message', conditionMessage(e))})
  }) # end of bootstrapping loop
  
  
  # Create love plot at baseline - first, prepare data, then plot it
  smd0_plot_data <- smd0 %>%
    group_by(confounder) %>%
    summarise(
      ci_lower.weighted = quantile(smd.weighted, 0.025, na.rm = T),
      ci_upper.weighted = quantile(smd.weighted, 0.975, na.rm = T),
      ci_lower.unweighted = quantile(smd.unweighted, 0.025, na.rm = T),
      ci_upper.unweighted = quantile(smd.unweighted, 0.975, na.rm = T),
    ) %>%
    merge(filter(smd0, bootstrap == 0) %>% select(-bootstrap), by = 'confounder') %>%
    pivot_longer(cols = c('smd.weighted', 'smd.unweighted'),
                 names_to = 'smd_type',
                 values_to = 'smd_value') %>%
    mutate(smd_type = factor(smd_type, c('smd.weighted', 'smd.unweighted'), c('Weighted', 'Unweighted')),
           ci_lower = ifelse(smd_type == 'Weighted', ci_lower.weighted, ci_lower.unweighted),
           ci_upper = ifelse(smd_type == 'Weighted', ci_upper.weighted, ci_upper.unweighted)) %>%
    select(-contains('weighted'))
  
  smd0_plot <- smd0_plot_data %>%
    ggplot(aes(x = smd_value, y = confounder, color = smd_type)) +
    geom_point() +
    # Colours
    scale_color_manual(values = c('Unweighted' = "#C23B01", 'Weighted' = "#2A52BD")) +
    # Axes
    scale_x_continuous(breaks = c(-1, -0.5, -0.1, 0, 0.1, 0.5, 1), limits = c(-1, 1)) +
    labs(x = 'SMD', y = '', color = 'Weights') +
    geom_vline(xintercept = c(-0.1, 0, 0.1), linetype = c("solid", "dashed", "solid"))
  
  
  # Create love plot at each f/u time point
  max_smd <- ceiling(max(abs(smd1$smd), na.rm = T))
  max_fu_period_for_plots <- ifelse(max_fu_period_for_initiation_plots, max_fu_period_for_discontinuation_plots)
  smd1_plot <- smd1 %>%
    filter(follow_up_period <= max_fu_period_for_plots) %>%
    
    # Group the follow-up periods
    mutate(follow_up_group = factor(case_when(follow_up_period <= 4 ~ 'Year 1 (follow-up periods 1-4)',
                                              follow_up_period <= 8 ~ 'Year 2 (follow-up periods 5-8)',
                                              follow_up_period <= 12 ~ 'Year 3 (follow-up periods 9-12)',
                                              follow_up_period > 12 ~ 'Year 4+ (follow-up periods 13+)'))) %>%
    
    # Create plot
    ggplot(aes(x = smd, y = confounder)) +
    geom_point(aes(color = factor(follow_up_group)), alpha = 0.7) +
    scale_x_continuous(breaks = c(-0.1, 0.1, seq(-max_smd, max_smd, 1)), limits = c(-max_smd, max_smd)) +
    labs(x = 'SMD', y = '', color = 'Follow-up year') +
    geom_vline(xintercept = c(-0.1, 0, 0.1), linetype = c("solid", "dashed", "solid")) +
    scale_color_manual(values = c('Year 1 (follow-up periods 1-4)' = '#f0c571', 'Year 2 (follow-up periods 5-8)' = '#59a89c', 'Year 3 (follow-up periods 9-12)' = '#7E4794', 'Year 4+ (follow-up periods 13+)' = '#e25759')[1:ceiling(max(filter(smd1, n >= 60)$follow_up_period)/4)]) # require at least 60 patients (30 per group) to make an assessment of SMD
  
  
  # Get outcome plots
  c(relative_results_bmi_plot, absolute_results_bmi_plot) %<-% get_outcome_plots(results_bmi, control = control, drug = drug, outcome_name = 'BMI')
  c(relative_results_weight_plot, absolute_results_weight_plot) %<-% get_outcome_plots(results_weight, control = control, drug = drug, outcome_name = 'Weight')
  c(relative_results_HbA1c_plot, absolute_results_HbA1c_plot) %<-% get_outcome_plots(results_HbA1c, control = control, drug = drug, outcome_name = 'HbA1c')
  
  
  # Add differences
  diffs_df <- rbind(
    create_diffs_df(results_bmi, 'bmi'),
    create_diffs_df(results_weight, 'weight'),
    create_diffs_df(results_HbA1c, 'HbA1c')
  )
  
  
  # Return results
  results <- list(# Save the plots (and by default their associated data)
    smd0_plot = smd0_plot, smd1_plot = smd1_plot,
    
    relative_results_bmi_plot = relative_results_bmi_plot, absolute_results_bmi_plot = absolute_results_bmi_plot, 
    relative_results_weight_plot = relative_results_weight_plot, absolute_results_weight_plot = absolute_results_weight_plot,
    relative_results_HbA1c_plot = relative_results_HbA1c_plot, absolute_results_HbA1c_plot = absolute_results_HbA1c_plot,
    diffs_df = diffs_df,
    
    models = models,
    
    # Also save weights (for Table 1 and other data checks)
    sw0 = weights_df)
  
  
  return(results)
  
}


run_analysis <- function(df,
                         analysis_type = 'per_protocol', bmi_censoring = T, sens4 = F, sens8 = F,
                         control = c('SGLT2s', 'DPP4s', 'just metformin'),
                         num.boot = nboot) {
  
  # Run analysis for each GLP1 agonist
  
  for (control_drug in control) {
    
    
    cat('\n\n---- Now running: Dulaglutide vs ', control_drug, ' ----', sep = '')
    choose_analysis_fn_outcome <- choose_analysis(df, drug = 'Dulaglutide', control = control_drug)
    if (sens4) {choose_analysis_fn_outcome$df <- choose_analysis_fn_outcome$df %>% filter(recruitment_date >= '2017-01-01' & recruitment_date < '2022-01-01')}
    dulaglutide <- bootstrap_fn_ipcw(choose_analysis_fn_outcome, 
                                     analysis_type = analysis_type,
                                     bmi_censoring = bmi_censoring, sens8 = sens8, drug = 'Dulaglutide',
                                     num.boot = num.boot)
    
    
    cat('\n\n---- Now running: Liraglutide vs ', control_drug, ' ----', sep = '')
    choose_analysis_fn_outcome <- choose_analysis(df, drug = 'Liraglutide', control = control_drug)
    if (sens4) {choose_analysis_fn_outcome$df <- choose_analysis_fn_outcome$df %>% filter(recruitment_date >= '2016-01-01' & recruitment_date < '2019-01-01')}
    liraglutide <- bootstrap_fn_ipcw(choose_analysis_fn_outcome, 
                                     analysis_type = analysis_type,
                                     bmi_censoring = bmi_censoring, sens8 = sens8, drug = 'Liraglutide',
                                     num.boot = num.boot)
    
    
    cat('\n\n---- Now running: Semaglutide vs ', control_drug, ' ----', sep = '')
    choose_analysis_fn_outcome <- choose_analysis(df, drug = 'Semaglutide', control = control_drug)
    if (sens4) {choose_analysis_fn_outcome$df <- choose_analysis_fn_outcome$df %>% filter(recruitment_date >= '2021-01-01' & recruitment_date < '2024-01-01')}
    semaglutide <- bootstrap_fn_ipcw(choose_analysis_fn_outcome, 
                                     analysis_type = analysis_type,
                                     bmi_censoring = bmi_censoring, sens8 = sens8, drug = 'Semaglutide',
                                     num.boot = num.boot)
    
    
    # Save results
    results <- list(dulaglutide = dulaglutide, liraglutide = liraglutide, semaglutide = semaglutide)
    if (control_drug == 'SGLT2s') {results_sglt2s <- results}
    if (control_drug == 'DPP4s') {results_dpp4s <- results}
    if (control_drug == 'just metformin' | control_drug == 'just metformin (sens.)') {results_just_metformin <- results}
  }

  
  if (! exists('results_sglt2s')) {results_sglt2s <- list()}
  if (! exists('results_dpp4s')) {results_dpp4s <- list()}
  if (! exists('results_just_metformin')) {results_just_metformin <- list()}
  
  
  results <- list(sglt2s = results_sglt2s, dpp4s = results_dpp4s, just_metformin = results_just_metformin)
  return(results)
  
}