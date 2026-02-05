# --- Parallelization: Setup to speed up calculations by using multiple CPU cores ---
# Set the number of cores. On HPC servers, use all available cores.
N_CORES <- parallel::detectCores() - 1
# N_CORES <- 110

# Initialize the future plan (to be called BEFORE each script)
setup_parallel <- function(n_workers = N_CORES) {
  plan(multisession, workers = n_workers)
  handlers(handler_progress(
    format = "[:bar] :current/:total (:percent) | Elapsed: :elapsed | ETA: :eta",
    clear = FALSE
  ))
  message(sprintf("Parallel plan activated: %d workers", n_workers))
}

# --- Output directories: Setup folder structure to automatically save results ---
DIR_BASE <- "results"
DIR_POWER_IND <- file.path(DIR_BASE, "power_individual")
DIR_POWER_HOSP <- file.path(DIR_BASE, "power_hospital")
DIR_SS <- file.path(DIR_BASE, "sample_size")

create_dirs <- function() {
  dirs <- c(DIR_POWER_IND, DIR_POWER_HOSP, 
            DIR_SS)
  lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE)
  invisible(NULL)
}

# -----------------------------------------------------------------------------
# Power - Scenarios for total power 1920
# -----------------------------------------------------------------------------

POWER_NSIM <- 1000  
POWER_CHUNK_SIZE <- 200
POWER_MAX_SS_DE <- 20000000  

POWER_PARAMS <- list(
  treat_effects = c(-0.2, -0.5),
  lambdas = c(0.115, 0.012),
  icc_values = c(0, 0.01, 0.05, 0.1, 0.3),  
  num_hosps = c(5, 30, 60),                
  sample_sizes = c(100, 500, 2000, 6000),  
  cens_values = c(0.5, 5),                  
  balancing_modes = c(1, 2))


# NOTE: For ICC = 0 no need to recalculate with DE (DE = 1)

make_power_scenarios <- function() {
  expand.grid(
    pop_treat_effect = POWER_PARAMS$treat_effects,
    lambda = POWER_PARAMS$lambdas,
    icc = POWER_PARAMS$icc_values,
    num_hosp = POWER_PARAMS$num_hosps,
    sample_size = POWER_PARAMS$sample_sizes,
    cens = POWER_PARAMS$cens_values,
    balancing_mode = POWER_PARAMS$balancing_modes,
    stringsAsFactors = FALSE  )}

# -----------------------------------------------------------------------------
# Sample Size - scenarios for sample size 240 x 2 (for design)
# -----------------------------------------------------------------------------

SS_NSIM <- 1000      
SS_MAX_PAT <- 3000   
SS_TIMEOUT <- 180000   


SS_PARAMS <- list(
  pte_values = c(-0.2, -0.5),
  lambda_values = c(0.115, 0.012),
  n_hosp_values = c(5, 30, 60),       
  icc_values = c(0, 0.01, 0.05, 0.1, 0.3), 
  cens_values = c(0.5, 5),
  balancing_modes = c(1, 2),
  n_per_hosp = c(20, 50, 100))

## search for patients with fixed number of hospitals
make_ss_scenarios <- function() {  
  expand.grid(
    pop_treat_effect = SS_PARAMS$pte_values,
    lambda = SS_PARAMS$lambda_values,
    num_hosp = SS_PARAMS$n_hosp_values,
    icc = SS_PARAMS$icc_values,
    cens = SS_PARAMS$cens_values,
    balancing_mode = SS_PARAMS$balancing_modes,
    stringsAsFactors = FALSE)
}

## search for number of hospitals with fixed patients
make_ss_scenarios_hosp <- function() { 
  expand.grid(
    pop_treat_effect = SS_PARAMS$pte_values,
    lambda = SS_PARAMS$lambda_values,
    num_paz = SS_PARAMS$n_per_hosp, 
    icc = SS_PARAMS$icc_values,
    cens = SS_PARAMS$cens_values,
    balancing_mode = SS_PARAMS$balancing_modes,
    stringsAsFactors = FALSE)
}