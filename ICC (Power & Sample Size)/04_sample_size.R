# =============================================================================
# ICC & Sample Size
# =============================================================================
# Finds the minimum sample size to achieve power >= 0.8
# Uses binary search
#
# Output: for each scenario, minimum n for 80% power
# =============================================================================

source("01_config.R")
source("02_functions.R")

create_dirs()
setup_parallel(N_CORES)

# =============================================================================
# FUNCTION TO PROCESS A SINGLE SAMPLE SIZE SCENARIO - individual
# =============================================================================

process_ss_scenario <- function(scenario_id, scen, nsim, max_n, 
                                dir_out, simula_fun) {
  
  filename <- file.path(dir_out, sprintf("scenario_%03d.rds", scenario_id))
  
  if (file.exists(filename)) {
    return(readRDS(filename))
  }
  
  message(sprintf(">>> Sample size scenario %d | icc=%.2f, hosp=%d, effect=%.1f",
                  scenario_id, scen$icc, scen$num_hosp, scen$pop_treat_effect))
  
  res <- tryCatch({
    sample_size_icc_binary(
      icc              = as.numeric(scen$icc),
      num_hosp         = as.integer(scen$num_hosp),
      pop_treat_effect = as.numeric(scen$pop_treat_effect),
      nsim             = as.integer(nsim),
      min_n            = 2,
      max_n            = as.integer(max_n),
      target_power     = 0.8,
      lambda           = as.numeric(scen$lambda),
      cens             = as.numeric(scen$cens),
      balancing_mode   = as.integer(scen$balancing_mode),
      simula_fun       = simula_fun
    )
  }, error = function(e) {
    message(sprintf("!!! Critical error Scenario %d: %s", scenario_id, e$message))
    NULL
  })
  
  if (is.null(res)) {
    res <- tibble(
      nsim = nsim,
      icc = scen$icc,
      num_hosp = scen$num_hosp,
      lambda = scen$lambda,
      cens = scen$cens,
      pop_treat_effect = scen$pop_treat_effect,
      balancing_mode = scen$balancing_mode,
      num_pat_group = NA_integer_,
      sample_size = NA_integer_,
      power = NA_real_,
      cv = NA_real_
    )
  }
  
  res <- res %>%
    mutate(scenario_id = scenario_id)
  
  saveRDS(res, filename)
  return(res)
}


# =============================================================================
# RUN SAMPLE SIZE - INDIVIDUAL DESIGN
# =============================================================================

run_ss_individual <- function() {
  
  cat("\n========== SAMPLE SIZE - INDIVIDUAL DESIGN ==========\n")
  
  scenarios <- make_ss_scenarios()
  cat(sprintf("Scenarios: %d\n", nrow(scenarios)))
  cat(sprintf("nsim per step: %d\n", SS_NSIM))
  cat(sprintf("Max n per group: %d\n", SS_MAX_PAT))
  
  with_progress({
    p <- progressor(steps = nrow(scenarios))
    
    results <- future_map(1:nrow(scenarios), function(i) {
      res <- process_ss_scenario(
        scenario_id = i,
        scen = scenarios[i, ],
        nsim = SS_NSIM,
        max_n = SS_MAX_PAT,
        dir_out = DIR_SS,
        simula_fun = simulate_survival_cohort_individual
      )
      p()
      res
    }, .options = furrr_options(seed = TRUE))
  })
  
  results_df <- bind_rows(results) %>%
    mutate(design = "individual")
  
  final_file <- file.path(DIR_SS, "sample_size_individual_FINAL.rds")
  saveRDS(results_df, final_file)
  cat(sprintf("\nSaved: %s\n", final_file))
  
  return(results_df)
}


# =============================================================================
# FUNCTION TO PROCESS A SINGLE SAMPLE SIZE SCENARIO - hospital
# =============================================================================

process_ss_scenario_hosp <- function(scenario_id, scen, nsim, max_n, 
                                     dir_out, simula_fun) {
  
  filename <- file.path(dir_out, sprintf("scenario_%03d.rds", scenario_id))
  
  if (file.exists(filename)) {
    return(readRDS(filename))
  }
  
  message(sprintf(">>> Sample size scenario %d | icc=%.2f, patients=%d, effect=%.1f",
                  scenario_id, scen$icc, scen$num_paz, scen$pop_treat_effect))
  
  res <- tryCatch({
    sample_hosp_size_binary(
      icc = scen$icc,
      n_per_hosp = scen$num_paz,
      pop_treat_effect = scen$pop_treat_effect,
      nsim = nsim,
      min_hosp = 2,
      max_hosp = 2000,
      target_power = 0.8,
      lambda = scen$lambda,
      cens = scen$cens,
      balancing_mode = scen$balancing_mode,
      simula_fun = simula_fun
    )
  }, error = function(e) {
    message(sprintf("Error in scenario %d: %s", scenario_id, e$message))
    NULL
  })
  
  if (is.null(res)) {
    res <- tibble(
      nsim = nsim,
      lambda = scen$lambda,
      cens =  scen$cens,
      icc = scen$icc,
      pop_treat_effect = scen$pop_treat_effect,
      balancing_mode = scen$balancing_mode,
      num_pat_group = scen$num_paz,  
      num_hosp = NA_integer_,        
      sample_size = NA_integer_,
      power = NA_real_,
      cv = NA_real_
    )
  }
  
  res <- res %>%
    mutate(scenario_id = scenario_id)
  
  saveRDS(res, filename)
  return(res)
}



# =============================================================================
# RUN SAMPLE SIZE - HOSPITAL DESIGN
# =============================================================================

run_ss_hospital <- function() {
  
  cat("\n========== SAMPLE SIZE - HOSPITAL DESIGN ==========\n")
  
  scenarios_hosp <- make_ss_scenarios_hosp()
  cat(sprintf("Scenarios: %d\n", nrow(scenarios_hosp)))
  cat(sprintf("nsim per step: %d\n", SS_NSIM))
  cat(sprintf("Max hosp: 2000\n"))
  
  # Separate directory for hospital
  dir_ss_hosp <- file.path(DIR_BASE, "sample_size_hospital_2")
  dir.create(dir_ss_hosp, recursive = TRUE, showWarnings = FALSE)
  
  with_progress({
    p <- progressor(steps = nrow(scenarios_hosp))
    
    results <- future_map(1:nrow(scenarios_hosp), function(i) {
      res <- process_ss_scenario_hosp(
        scenario_id = i,
        scen = scenarios_hosp[i, ],
        nsim = SS_NSIM,
        max_n = 500,
        dir_out = dir_ss_hosp,
        simula_fun = simulate_survival_cohort_hospital
      )
      p()
      res
    }, .options = furrr_options(seed = TRUE))
  })
  
  results_df <- bind_rows(results) %>%
    mutate(design = "hospital")
  
  final_file <- file.path(dir_ss_hosp, "sample_size_hospital_FINAL.rds")
  saveRDS(results_df, final_file)
  cat(sprintf("\nSaved: %s\n", final_file))
  
  return(results_df)
}


# =============================================================================
# MAIN
# =============================================================================

ss_individual <- run_ss_individual()
ss_hospital   <- run_ss_hospital()

ss_combined <- bind_rows(ss_individual, ss_hospital)
saveRDS(ss_combined, file.path(DIR_BASE, "SAMPLE_SIZE_ALL_RESULTS.rds"))
cat("\n\nAll Sample Size results saved.\n")
