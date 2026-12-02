# Does adding the truncal mutations (t0 -> ECA) improve the CellColonies fits?
# Simulates data with known times from each scenario and fits the four
# variants of each model:
#   base / truncal  x  mu_clock fixed (omega inferred) / mu_clock inferred (omega fixed)
# then reports, per scenario and variant, the error of the posterior median,
# the width of the 90% interval and its coverage, averaged over replicates.
# Usage: Rscript test/simulate_and_fit_truncal.R   (from the project folder)
suppressPackageStartupMessages({library(cmdstanr); library(dplyr)})

n_rep <- 5
truth <- list(t_eca = 8, t_mrca_primary = 30, t_seed = 40, t_mrca_relapse = 50,
              omega = 0.7, rho_gcv = 2, mu_clock = 5e-10)
const <- list(l_diploid = 6e9, Sample_1 = 40, Sample_2 = 72,
              rho_gcv_alpha = 4, rho_gcv_beta = 2,   # prior mean 2
              N_min = 1e6, N_max = 1e7,
              phi_clock = 0.01, phi_gcv = 0.01)
# mu_clock fixed, omega inferred
const_fixed_mu <- list(mu_clock = truth$mu_clock, omega_alpha = 7, omega_beta = 10)    # prior mean 0.7 / day
# omega fixed, mu_clock inferred
const_infer_mu <- list(omega = truth$omega, mu_clock_alpha = 2, mu_clock_beta = 2 / truth$mu_clock)

lam_cl  <- 2 * const$l_diploid * truth$omega * truth$mu_clock
lam_gcv <- lam_cl * truth$rho_gcv
dt_tr   <- truth$t_eca
dt_pr   <- truth$t_mrca_primary - truth$t_eca
dt_rel  <- truth$t_mrca_relapse - truth$t_eca
rnb <- function(mu, phi) rnbinom(1, mu = mu, size = 1 / phi)

simulate <- function(sc){
  cl <- function(dt) rnb(lam_cl * dt, const$phi_clock)
  gv <- function(dt) rnb(lam_gcv * dt, const$phi_gcv)
  d <- list(m_clock_truncal = cl(dt_tr), m_clock_primary = cl(dt_pr), m_clock_relapse = cl(dt_rel))
  if (sc %in% c("GG", "GC")) { d$m_gcv_truncal <- gv(dt_tr); d$m_gcv_primary <- gv(dt_pr) }
  if (sc == "GG") d$m_gcv_relapse <- gv(dt_rel)
  if (sc == "CG") d$m_gcv_relapse <- gv(truth$t_mrca_relapse - truth$t_seed)
  if (sc == "GC") d$m_gcv_relapse <- gv(truth$t_seed - truth$t_eca)
  d
}

variants <- expand.grid(rate = c("fixed_mu", "infer_mu"), truncal = c(FALSE, TRUE), stringsAsFactors = FALSE)
pars <- c("t_eca", "t_mrca_primary", "t_seed", "t_mrca_relapse", "omega", "mu_clock", "rho_gcv")

models <- list()
get_mod <- function(sc, rate, truncal){
  f <- paste0(sc, "_CellColonies", if (rate == "infer_mu") "_mu" else "", if (truncal) "_tr" else "", ".stan")
  if (is.null(models[[f]])) models[[f]] <<- cmdstan_model(file.path("inst/stan", f), quiet = TRUE)
  models[[f]]
}

res <- list()
set.seed(42)
for (sc in c("CC", "GG", "CG", "GC")) for (r in seq_len(n_rep)) {
  sim <- simulate(sc)
  for (i in seq_len(nrow(variants))) {
    v <- variants[i, ]
    data <- c(sim, const, if (v$rate == "fixed_mu") const_fixed_mu else const_infer_mu)
    if (!v$truncal) data$m_clock_truncal <- data$m_gcv_truncal <- NULL
    fit <- get_mod(sc, v$rate, v$truncal)$sample(
      data = data, chains = 4, parallel_chains = 4, iter_warmup = 1000, iter_sampling = 1000,
      adapt_delta = 0.95, refresh = 0, show_messages = FALSE, show_exceptions = FALSE, seed = r)
    # inferred parameters only (omega is data when mu_clock is inferred, and vice versa)
    p <- setdiff(intersect(pars, fit$metadata()$stan_variables), names(data))
    s <- fit$summary(p, "median", ~quantile(.x, c(.05, .95)), "rhat")
    names(s)[3:4] <- c("q05", "q95")
    s$truth <- unlist(truth[s$variable])
    d <- fit$diagnostic_summary(quiet = TRUE)
    res[[length(res) + 1]] <- s %>% mutate(scenario = sc, rep = r, rate = v$rate,
                                           model = if (v$truncal) "truncal" else "base",
                                           divergences = sum(d$num_divergent))
  }
  cat(sc, "replicate", r, "done\n")
}

res <- bind_rows(res) %>%
  mutate(scale = ifelse(variable == "mu_clock", 1e-10, 1),     # mu_clock in units of 1e-10
         abs_err = abs(median - truth) / scale, width = (q95 - q05) / scale,
         covered = q05 <= truth & truth <= q95)
saveRDS(res, "test/simulate_and_fit_truncal.rds")

summ <- res %>% group_by(rate, scenario, variable, model) %>%
  summarise(abs_err = mean(abs_err), ci90_width = mean(width), coverage = mean(covered),
            max_rhat = max(rhat), divergences = sum(divergences), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = model, values_from = c(abs_err, ci90_width, coverage, max_rhat, divergences)) %>%
  mutate(width_ratio = ci90_width_truncal / ci90_width_base) %>%
  arrange(rate, factor(scenario, c("CC", "GG", "CG", "GC")), factor(variable, pars))

options(width = 200)
for (rt in unique(summ$rate)) {
  cat("\n=====", if (rt == "fixed_mu") "mu_clock FIXED, omega inferred" else "omega FIXED, mu_clock inferred",
      "=====  (mean over", n_rep, "replicates; mu_clock in 1e-10 units)\n")
  print(as.data.frame(summ %>% filter(rate == rt) %>% select(-rate)), digits = 3, row.names = FALSE)
}
