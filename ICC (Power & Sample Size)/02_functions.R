# =============================================================================
# Simulation functions + helpers for chunking/checkpoint
# =============================================================================

library(simsurv)
library(survival)
library(tidyverse)
library(parallel)
library(lme4)
library(coxme)
library(frailtypack)
library(parfm)

# =============================================================================
# HELPER FUNCTIONS FOR CHUNKING AND CHECKPOINT
# =============================================================================

#' Runs a function with checkpointing per chunk
#' 
#' @param scenario_id Unique scenario ID (used for filename)
#' @param n_rep Total number of replicates
#' @param chunk_size Size of each chunk
#' @param dir_out Output directory
#' @param rep_fun Function to run for each replicate (must return a data.frame/tibble)
#' @param ... Arguments passed to rep_fun
#' @return tibble with aggregated results
run_with_chunks_parallel <- function(scenario_id, n_rep, chunk_size, dir_out, rep_fun, 
                                     n_workers = N_CORES, timeout_sec = 120, ...) {
  
  summary_file <- file.path(dir_out, sprintf("scenario_%s_summary.rds", scenario_id))
  if (file.exists(summary_file)) {
    message(sprintf("Scenario %s already completed", scenario_id))
    return(readRDS(summary_file))
  }
  
  message(sprintf("Scenario %s: parallelizing %d replicates with %d workers (timeout %ds)", 
                  scenario_id, n_rep, n_workers, timeout_sec))
  
 plan(multisession, workers = n_workers)
  
 all_results <- list()
  attempts <- 0
  max_attempts <- n_rep * 3  # Max 3x attempts (if many fail)
  
  while (length(all_results) < n_rep && attempts < max_attempts) {
    needed <- n_rep - length(all_results)
    message(sprintf("  Attempt: %d valid replicates, %d needed", length(all_results), needed))
    
   futures_list <- lapply(seq_len(needed), function(i) {
      future({
        tryCatch({
          rep_fun(...)
        }, error = function(e) {
          NULL
        })
      }, seed = TRUE)
    })
    
    batch_results <- lapply(futures_list, function(fut) {
      tryCatch({
        value(fut, timeout = timeout_sec)
      }, FutureError = function(e) {
        if (grepl("timeout", conditionMessage(e), ignore.case = TRUE)) {
          message("Replicate timeout")
        }
        NULL
      }, error = function(e) {
        NULL
      })
    })
    
    valid_results <- batch_results[!sapply(batch_results, is.null)]
    all_results <- c(all_results, valid_results)
    
    attempts <- attempts + needed
    message(sprintf("  Batch completed: %d/%d valid (total: %d/%d)", 
                    length(valid_results), needed, length(all_results), n_rep))
  }
  
  # Truncate to n_rep if we have more
  if (length(all_results) > n_rep) {
    all_results <- all_results[1:n_rep]
  }
  
  results_df <- bind_rows(all_results)
  
saveRDS(results_df, summary_file)
  message(sprintf("Scenario %s completed: %d/%d valid replicates", 
                  scenario_id, nrow(results_df), n_rep))
  
  return(results_df)
}

#' Loads all results from a chunk directory
#' 
#' @param dir_out Directory containing .rds files
#' @param pattern Regex pattern to filter files (default: all .rds)
#' @return tibble with all results
load_all_results <- function(dir_out, pattern = "\\.rds$") {
  files <- list.files(dir_out, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) return(tibble())
  
  results <- lapply(files, function(f) {
    tryCatch(readRDS(f), error = function(e) NULL)
  })
  
  bind_rows(results)
}

#' Combines scenario chunks into a summary file
#' 
#' @param scenario_id Scenario ID
#' @param dir_out Output directory
#' @param summary_fun Aggregation function (takes tibble, returns tibble)
combine_chunks <- function(scenario_id, dir_out, summary_fun = NULL) {
  pattern <- sprintf("scenario_%s_chunk_", scenario_id)
  files <- list.files(dir_out, pattern = pattern, full.names = TRUE)
  
  if (length(files) == 0) return(NULL)
  
  all_data <- bind_rows(lapply(files, readRDS))
  
  if (!is.null(summary_fun)) {
    all_data <- summary_fun(all_data)
  }
  
  # Save summary and remove chunks
  summary_file <- file.path(dir_out, sprintf("scenario_%s_summary.rds", scenario_id))
  saveRDS(all_data, summary_file)
  
  # Optional: remove chunks after combination
  # file.remove(files)
  
  return(all_data)
}

#' Checks if a scenario is already complete
#' 
#' @param scenario_id Scenario ID
#' @param n_rep Total number of replicates requested
#' @param chunk_size Chunk size
#' @param dir_out Output directory
#' @return TRUE if complete, FALSE otherwise
is_scenario_complete <- function(scenario_id, n_rep, chunk_size, dir_out) {
  # First check if the summary file exists
  summary_file <- file.path(dir_out, sprintf("scenario_%s_summary.rds", scenario_id))
  if (file.exists(summary_file)) return(TRUE)
  
  
  # Otherwise count chunks
  n_chunks_expected <- ceiling(n_rep / chunk_size)
  pattern <- sprintf("scenario_%s_chunk_", scenario_id)
  files <- list.files(dir_out, pattern = pattern)
  
  return(length(files) >= n_chunks_expected)
}


# =============================================================================
# SIMULATION FUNCTIONS
# =============================================================================

# 1A) Simulate survival cohort - INDIVIDUAL design

simulate_survival_cohort_individual <- function(num_hosp, 
                                                sample_size,
                                                balancing_mode = 1,
                                                icc, 
                                                pop_treat_effect, 
                                                lambda, 
                                                gammas = 1,
                                                cens = 2) {
  
  if (balancing_mode == 1) {
    num_pat_group <- rep(floor(sample_size / num_hosp), num_hosp)
    resto <- sample_size - sum(num_pat_group)
    if (resto > 0) num_pat_group[1:resto] <- num_pat_group[1:resto] + 1
  } 
  
  if (balancing_mode == 2) {
    mean_size <- sample_size / num_hosp
    var_factor <- rgamma(num_hosp, shape = 1 / 0.3^2, scale = 0.3^2)
    var_factor <- var_factor / mean(var_factor)
    
    num_pat_group <- mean_size * var_factor
    num_pat_group <- num_pat_group / sum(num_pat_group) * sample_size
    num_pat_group <- round(num_pat_group)
    
    num_pat_group[num_pat_group <= 0] <- 1
    
    diff <- sample_size - sum(num_pat_group)
    if (diff != 0) {
      if (diff > 0) {
        adjust_index <- sample(1:num_hosp, 1)
      } else {
        valid_indices <- which(num_pat_group > abs(diff))
        if (length(valid_indices) == 0) valid_indices <- which.max(num_pat_group)
        adjust_index <- sample(valid_indices, 1)
      }
      num_pat_group[adjust_index] <- num_pat_group[adjust_index] + diff
    }
  }
  
  tot_patients <- sum(num_pat_group)
  var_resid <- (pi^2) / 6
  sigma2_hosp <- abs((icc / (1 - icc)) * var_resid)
  sigma_hosp <- sqrt(sigma2_hosp)
  
  
  hospital <- rep(1:num_hosp, times = num_pat_group)
  cov <- data.frame(
    id = 1:tot_patients,
    hospital = hospital,
    treat = rbinom(tot_patients, 1, 0.5)
  )
  
  cluster_effect <- rnorm(num_hosp, mean = 0, sd = sigma_hosp)
  cov$cluster_eff <- cluster_effect[cov$hospital]
  
  beta <- c(treat = pop_treat_effect, cluster_eff = 1)
  
  dati_sopravvivenza <- simsurv(
    dist = "weibull",
    lambdas = lambda,
    gammas = gammas,
    x = cov[, c("treat", "cluster_eff")],
    betas = beta,
    maxt = cens * (log(2) / lambda)
  )
  
  cohort <- merge(cov, dati_sopravvivenza, by = "id")
  cohort$sigma_hosp <- as.numeric(sigma_hosp[1])
  cohort$icc <- as.numeric(icc[1])
  cohort$cens_prop <- mean(cohort$status == 0)
  
  cluster_sizes <- table(cohort$hospital)
  cohort$cv <- sd(cluster_sizes) / mean(cluster_sizes)
  return(cohort)
}


# 1B) Simulate survival cohort - HOSPITAL design
# Each hospital receives only one treatment (cluster-randomized)
simulate_survival_cohort_hospital <- function(num_hosp, 
                                              sample_size,
                                              balancing_mode = 1,
                                              icc, 
                                              pop_treat_effect, 
                                              lambda, 
                                              gammas = 1,
                                              cens = 2) {
  
  if (balancing_mode == 1) {
    num_pat_group <- rep(floor(sample_size / num_hosp), num_hosp)
    resto <- sample_size - sum(num_pat_group)
    if (resto > 0) num_pat_group[1:resto] <- num_pat_group[1:resto] + 1
  } 
  
  if (balancing_mode == 2) {
    mean_size <- sample_size / num_hosp
    var_factor <- rgamma(num_hosp, shape = 1 / 0.3^2, scale = 0.3^2)
    var_factor <- var_factor / mean(var_factor)
    
    num_pat_group <- mean_size * var_factor
    num_pat_group <- num_pat_group / sum(num_pat_group) * sample_size
    num_pat_group <- round(num_pat_group)
    
    num_pat_group[num_pat_group <= 0] <- 1
    
    diff <- sample_size - sum(num_pat_group)
    if (diff != 0) {
      if (diff > 0) {
        adjust_index <- sample(1:num_hosp, 1)
      } else {
        valid_indices <- which(num_pat_group > abs(diff))
        if (length(valid_indices) == 0) valid_indices <- which.max(num_pat_group)
        adjust_index <- sample(valid_indices, 1)
      }
      num_pat_group[adjust_index] <- num_pat_group[adjust_index] + diff
    }
  }
  
  tot_patients <- sum(num_pat_group)
  var_resid <- (pi^2) / 6
  sigma2_hosp <- abs((icc / (1 - icc)) * var_resid)
  sigma_hosp <- sqrt(sigma2_hosp)
  
  
  num_pat_group <- round(num_pat_group)
  num_pat_group[!is.finite(num_pat_group)] <- 1
  num_pat_group[num_pat_group < 1] <- 1
  
  diff <- sample_size - sum(num_pat_group)
  if (diff != 0) {
    idx <- which.max(num_pat_group)
    num_pat_group[idx] <- num_pat_group[idx] + diff
  }
  
  hospital <- rep(1:num_hosp, times = num_pat_group)
  
  hospital_treat <- rbinom(num_hosp, 1, 0.5)
  treat <- hospital_treat[hospital]
  
  cov <- data.frame(
    id = 1:tot_patients,
    hospital = hospital,
    treat = treat
  )
  
  cluster_effect <- rnorm(num_hosp, mean = 0, sd = sigma_hosp)
  cov$cluster_eff <- cluster_effect[cov$hospital]
  
  beta <- c(treat = pop_treat_effect, cluster_eff = 1)
  
  dati_sopravvivenza <- simsurv(
    dist = "weibull",
    lambdas = lambda,
    gammas = gammas,
    x = cov[, c("treat", "cluster_eff")],
    betas = beta,
    maxt = cens * (log(2) / lambda)
  )
  
  cohort <- merge(cov, dati_sopravvivenza, by = "id")
  cohort$sigma_hosp <- as.numeric(sigma_hosp[1])
  cohort$icc <- as.numeric(icc[1])
  cohort$cens_prop <- mean(cohort$status == 0)
  
  cluster_sizes <- table(cohort$hospital)
  cohort$cv <- sd(cluster_sizes) / mean(cluster_sizes)
 
  return(cohort)
}


# =============================================================================
# POWER FUNCTION 
# =============================================================================

surv_power_function <- function(simula_coorte_fun, simula_args = list(), nsim = 100) {
  
  p_values_icc <- numeric(nsim)
  significant <- logical(nsim)
  prop_cens <- numeric(nsim)
  cv_empirico_vec <- numeric(nsim)
  
  for (i in 1:nsim) {
    cohort <- do.call(simula_coorte_fun, simula_args)
    
    cluster_sizes <- table(cohort$hospital) 
    cv_empirico_vec[i] <- sd(cluster_sizes) / mean(cluster_sizes)  
    
    if (i == 1) {
      sigma_hosp <- unique(cohort$sigma_hosp)
      icc <- simula_args$icc
      num_hosp <- length(unique(cohort$hospital))
      num_pat_group_mean <- nrow(cohort) / num_hosp
      sample_size <- nrow(cohort)
    }
    
    prop_cens[i] <- mean(cohort$status == 0, na.rm = TRUE)
    
    mod_icc <- coxph(Surv(eventtime, status) ~ treat + cluster(hospital), data = cohort)
    p_val_icc <- summary(mod_icc)$coefficients["treat", "Pr(>|z|)"]
    p_values_icc[i] <- p_val_icc
    significant[i] <- p_val_icc < 0.05
  }
  
  power <- mean(significant)
  cv <- mean(cv_empirico_vec)
  prop_cens_mean <- mean(prop_cens, na.rm = TRUE)
  
  tibble(
    nsim = nsim,
    icc = icc,
    num_hosp = num_hosp,
    num_pat_group_mean = num_pat_group_mean,
    sample_size = sample_size,
    power = power,
    cv = cv, 
    prop_cens = prop_cens_mean
  )
}



# =============================================================================
# SAMPLE SIZE FUNCTION  - SEARCH FOR N PATIENTS
# =============================================================================

sample_size_icc_binary <- function(icc, num_hosp, pop_treat_effect, 
                                   nsim = 500,
                                   min_n = 2, max_n = 300,
                                   target_power = 0.8,
                                   lambda = 0.1, gammas = 1, 
                                   cens = 2, balancing_mode = 1,
                                   simula_fun = simulate_survival_cohort_individual) {
  
  estimate_power <- function(npt) {
    significant <- logical(nsim)
    cv_values <- numeric(nsim) 
    
    for (i in 1:nsim) {
      cohort <- tryCatch({
        simula_fun(
          num_hosp = num_hosp,
          sample_size = npt * num_hosp,
          icc = icc,
          pop_treat_effect = pop_treat_effect,
          lambda = lambda,
          gammas = gammas,
          cens = cens,
          balancing_mode = balancing_mode
        )
      }, error = function(e) NULL)
      
      if (is.null(cohort)) {
        cv_values[i] <- NA
        next
      }
      
     cv_values[i] <- unique(cohort$cv)[1]
      
      mod <- tryCatch({
        coxph(Surv(eventtime, status) ~ treat + cluster(hospital), data = cohort)
      }, error = function(e) NULL)
      
      if (!is.null(mod)) {
        p_val <- summary(mod)$coefficients["treat", "Pr(>|z|)"]
        significant[i] <- p_val < 0.05
      }
    }
    
    list(
      power = mean(significant, na.rm = TRUE), 
      cv_res = mean(cv_values, na.rm = TRUE)
    )
  }
  
# Binary Search logic
  low <- min_n
  high <- max_n
  result_n <- NA
  result_power <- NA
  final_cv <- NA_real_ 
  
  res_max <- estimate_power(high)
  if (res_max$power < target_power) {
    message(sprintf("Warning: power = %.2f with n = %d < target %.2f", 
                    res_max$power, high, target_power))
    result_n <- high
    result_power <- res_max$power
    final_cv <- res_max$cv_res
  } else {

    while (high - low > 1) {
      mid <- floor((low + high) / 2)
      res_mid <- estimate_power(mid)
      
      message(sprintf("  n = %d, power = %.3f, mean CV = %.3f", 
                      mid, res_mid$power, res_mid$cv_res))
      
      if (res_mid$power >= target_power) {
        high <- mid
        result_n <- mid
        result_power <- res_mid$power
        final_cv <- res_mid$cv_res 
      } else {
        low <- mid
      }
    }
    
    if (is.na(result_n)) {
      res_last <- estimate_power(high)
      result_n <- high
      result_power <- res_last$power
      final_cv <- res_last$cv_res
    }
  }
  
  tibble(
    nsim = nsim,
    icc = icc,
    num_hosp = num_hosp,
    lambda = lambda,
    cens = cens,
    pop_treat_effect = pop_treat_effect,
    balancing_mode = balancing_mode,
    num_pat_group = result_n,
    sample_size = result_n * num_hosp,
    power = result_power,
    cv = final_cv
  )
}



# =============================================================================
#  SAMPLE SIZE FUNCTION  - SEARCH FOR N HOSPITALS
# =============================================================================

sample_hosp_size_binary <- function(icc, 
                                    n_per_hosp = 10, 
                                    pop_treat_effect, 
                                    nsim = 30,
                                    min_hosp = 5,   
                                    max_hosp = 500, 
                                    target_power = 0.8,
                                    lambda = 0.1, 
                                    gammas = 1, 
                                    cens = 2, 
                                    balancing_mode = 1,
                                    simula_fun = simulate_survival_cohort_hospital) {
  
  estimate_power_hosp <- function(nh) {
    significant <- logical(nsim)
    cv_vector <- numeric(nsim)
    current_total_sample = n_per_hosp * nh
    
    for (i in 1:nsim) {
      cohort <- tryCatch({
        simulate_survival_cohort_hospital(
          num_hosp = nh,
          sample_size = current_total_sample,
          icc = icc,
          pop_treat_effect = pop_treat_effect,
          lambda = lambda,
          gammas = gammas,
          cens = cens,
          balancing_mode = balancing_mode
        )
      }, error = function(e) NULL)
      
      if (is.null(cohort)) {
        significant[i] <- NA
        cv_vector[i] <- NA
        next
      }
   
      cv_vector[i] <- unique(cohort$cv) 
      
      mod <- tryCatch({
        coxph(Surv(eventtime, status) ~ treat + cluster(hospital), data = cohort)
      }, error = function(e) NULL)
      
      if (!is.null(mod)) {
        p_val <- summary(mod)$coefficients["treat", "Pr(>|z|)"]
        significant[i] <- p_val < 0.05
      } else {
        significant[i] <- NA
      }
    }
    
    list(
      power = mean(significant, na.rm = TRUE), 
      cv = mean(cv_vector, na.rm = TRUE)
    )
  }
  
# Binary Search logic
  low <- min_hosp
  high <- max_hosp
  result_hosp <- NA
  result_power <- NA
  current_cv <- NA_real_
  
  message(sprintf("Initial verification with %d hospitals...", high))
  res_max <- estimate_power_hosp(high)
  power_max <- res_max$power
  current_cv <- res_max$cv
  
  if (power_max < target_power) {
    message(sprintf("Unreachable target: power = %.2f with %d hospitals", power_max, high))
    result_hosp <- Inf
    result_power <- power_max
  } else {
    while (high - low > 1) {
      mid <- floor((low + high) / 2)
      res_mid <- estimate_power_hosp(mid)
      
      power_mid <- res_mid$power
      current_cv <- res_mid$cv  
      
      message(sprintf("  Hospitals = %d, power = %.3f", mid, power_mid))
      
      if (power_mid >= target_power) {
        high <- mid
        result_hosp <- mid
        result_power <- power_mid
      } else {
        low <- mid
      }
    }
    
    if (is.na(result_hosp)) {
      res_final <- estimate_power_hosp(high)
      result_hosp <- high
      result_power <- res_final$power
      current_cv <- res_final$cv
    }
  }
  
  return(tibble(
    nsim = nsim,
    icc = icc,
    lambda = lambda,
    cens = cens,
    pop_treat_effect = pop_treat_effect,
    balancing_mode = balancing_mode,
    num_pat_group = n_per_hosp,
    num_hosp = result_hosp,
    sample_size = if(is.infinite(result_hosp)) Inf else result_hosp * n_per_hosp,
    power = result_power,
    cv = current_cv
  ))
}