# Simulate data from each scenario with known times and check recovery.
# Usage: Rscript test/simulate_and_fit.R   (from the project folder)
suppressPackageStartupMessages(library(cmdstanr))
set.seed(42)

truth <- list(t_eca = 8, t_mrca_primary = 30, t_seed = 40, t_mrca_relapse = 50,
              omega = 0.7, rho_gcv = 2)
const <- list(l_diploid = 6e9, mu_clock = 5e-10, Sample_1 = 40, Sample_2 = 72,
              omega_alpha = 7, omega_beta = 10,      # prior mean 0.7 / day
              rho_gcv_alpha = 4, rho_gcv_beta = 2,   # prior mean 2
              N_min = 1e6, N_max = 1e7,
              phi_clock = 0.01, phi_gcv = 0.01)

lam_cl  <- 2 * const$l_diploid * truth$omega * const$mu_clock
lam_gcv <- lam_cl * truth$rho_gcv
dt_pr   <- truth$t_mrca_primary - truth$t_eca
dt_rel  <- truth$t_mrca_relapse - truth$t_eca
rnb <- function(mu, phi) rnbinom(1, mu = mu, size = 1 / phi)

sim <- list(
  CC = list(m_clock_primary = rnb(lam_cl * dt_pr, const$phi_clock),
            m_clock_relapse = rnb(lam_cl * dt_rel, const$phi_clock)),
  GG = list(m_clock_primary = rnb(lam_cl * dt_pr, const$phi_clock),
            m_gcv_primary   = rnb(lam_gcv * dt_pr, const$phi_gcv),
            m_clock_relapse = rnb(lam_cl * dt_rel, const$phi_clock),
            m_gcv_relapse   = rnb(lam_gcv * dt_rel, const$phi_gcv)),
  CG = list(m_clock_primary = rnb(lam_cl * dt_pr, const$phi_clock),
            m_clock_relapse = rnb(lam_cl * dt_rel, const$phi_clock),
            m_gcv_relapse   = rnb(lam_gcv * (truth$t_mrca_relapse - truth$t_seed), const$phi_gcv)),
  GC = list(m_clock_primary = rnb(lam_cl * dt_pr, const$phi_clock),
            m_gcv_primary   = rnb(lam_gcv * dt_pr, const$phi_gcv),
            m_clock_relapse = rnb(lam_cl * dt_rel, const$phi_clock),
            m_gcv_relapse   = rnb(lam_gcv * (truth$t_seed - truth$t_eca), const$phi_gcv))
)

pars <- c("t_eca", "t_mrca_primary", "t_seed", "t_mrca_relapse", "omega", "rho_gcv")
for (sc in names(sim)) {
  mod <- cmdstan_model(file.path("stan", paste0(sc, ".stan")), quiet = TRUE)
  fit <- mod$sample(data = c(sim[[sc]], const), chains = 4, parallel_chains = 4,
                    iter_warmup = 1000, iter_sampling = 1000, refresh = 0,
                    show_messages = FALSE, seed = 1)
  p <- intersect(pars, fit$metadata()$stan_variables)
  s <- fit$summary(p, "median", ~quantile(.x, c(.05, .95)), "rhat", "ess_bulk")
  s$truth <- unlist(truth[s$variable])
  cat("\n=====", sc, "=====  data:", paste(names(sim[[sc]]), unlist(sim[[sc]]), sep = "=", collapse = ", "), "\n")
  print(as.data.frame(s), digits = 3, row.names = FALSE)
  d <- fit$diagnostic_summary(quiet = TRUE)
  cat("divergences:", sum(d$num_divergent), " max treedepth hits:", sum(d$num_max_treedepth), "\n")
}
