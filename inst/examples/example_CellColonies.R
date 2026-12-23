# Example: timing a cell-colony experiment with the TOSCA "CellColonies" models
#
# Design: a single OCI cell is isolated at day 0 and grown in DMSO ("C") or
# GCV ("G"); after 40 days one cell is picked and expanded for 32 more days in
# DMSO or GCV. Four scenarios: CC, GG, CG, GC (medium before / after day 40).
#
# The mutation counts below are simulated from known values, so the fit can
# be checked against the truth:
#   t_eca = 8, t_mrca_primary = 30, t_mrca_relapse = 50 (days),
#   medium switch at day 40 (= t_seed), omega = 0.7 / day, rho_gcv = 2.
#
# Run from the package folder with:  devtools::load_all(); source("inst/examples/example_CellColonies.R")

library(TOSCA)
library(dplyr)
library(ggplot2)

isolation = "2025-01-01"   # day 0: single-cell isolation
sample_1  = "2025-02-10"   # day 40
sample_2  = "2025-03-14"   # day 72

# ---- 1. Inputs -------------------------------------------------------------

# Samples: the isolation is the time origin (first row), then the two samples
samples = data.frame(
  Name = c("Isolation", "Primary", "Relapse"),
  Date = c(isolation, sample_1, sample_2)
)

# Therapies: the exposure to the mutagenic medium (class "Mutagenic").
# The scenario is deduced from these periods; for CC use therapies = NULL.
gcv_exposure = list(
  CC = NULL,
  GG = data.frame(Name = "GCV", Class = "Mutagenic", Start = isolation, End = sample_2),
  CG = data.frame(Name = "GCV", Class = "Mutagenic", Start = sample_1,  End = sample_2),
  GC = data.frame(Name = "GCV", Class = "Mutagenic", Start = isolation, End = sample_1)
)

# Mutations: private clonal mutations of each sample.
# Clock-like ones are "clock-like primary/relapse"; the GCV-signature ones are
# "<medium name> primary/relapse" (here "GCV primary" / "GCV relapse").
make_mutations = function(clock_primary, clock_relapse, gcv_primary = NA, gcv_relapse = NA){
  m = data.frame(
    Name = c("SBS clock primary", "SBS clock relapse", "SBS GCV primary", "SBS GCV relapse"),
    Length = 3e9,
    Karyotype = "1:1",
    Type = c("clock-like primary", "clock-like relapse", "GCV primary", "GCV relapse"),
    Value = c(clock_primary, clock_relapse, gcv_primary, gcv_relapse)
  )
  m %>% filter(!is.na(Value))
}

mutations = list(
  CC = make_mutations(clock_primary = 99,  clock_relapse = 161),
  GG = make_mutations(clock_primary = 84,  clock_relapse = 231, gcv_primary = 222, gcv_relapse = 326),
  CG = make_mutations(clock_primary = 110, clock_relapse = 197, gcv_relapse = 74),
  GC = make_mutations(clock_primary = 128, clock_relapse = 145, gcv_primary = 194, gcv_relapse = 249)
)

# Parameters (time unit: days).
#   mu_clock            clock-like mutation rate (per bp per division)
#   omega_alpha/beta    gamma prior on the division rate omega (per day); if
#                       omitted, a prior is derived from N_min/N_max
#   N_min/N_max         cells at the second sample (Index = its name)
#   phi_clock, phi_gcv  negative-binomial overdispersion
#   rho_gcv_alpha/beta  gamma prior on rho_gcv = mu_gcv / mu_clock. In CG it is
#                       NOT identifiable from the data alone: use the posterior
#                       of the GG / GC lines as an informative prior.
parameters = data.frame(
  Name  = c("mu_clock", "omega_alpha", "omega_beta", "N_min", "N_max",
            "phi_clock", "phi_gcv", "rho_gcv_alpha", "rho_gcv_beta"),
  Value = c(1e-9, 7, 10, 1e6, 1e7, 0.01, 0.01, 4, 2),
  Index = c(NA, NA, NA, "Relapse", "Relapse", NA, NA, NA, NA)
)

# ---- 2. Fit -----------------------------------------------------------------

fits = list()
for (scenario in c("CC", "GG", "CG", "GC")) {
  x = init(
    mutations = mutations[[scenario]],
    parameters = parameters,
    samples = samples,
    therapies = gcv_exposure[[scenario]],
    sample_name = paste0("Colony ", scenario)
  )
  fits[[scenario]] = TOSCA::fit(
    x,
    model_name = "CellColonies",
    n_iterations = 2000,
    n_chains = 4,
    warm_up = 1000,
    adapt_delta = 0.95
  )
}

# ---- 3. Results ---------------------------------------------------------------

x = fits[["CG"]]

summary_CG = get_fit_summary(x)               # timings in days from the isolation
print(summary_CG)
get_colony_scenario(x)                        # "CG"
days_from(x, parameter = "t_seed", from = sample_1)   # medium switch, days from sample 1

plot_timing(x)                    # posteriors on the experiment timeline (media in the background)
plot_timing_MAP(x)                # half-violins, MAP and 90% interval
plot_ppc(x)                       # posterior predictive checks
plot_prior_vs_posterior(x)        # omega and rho_gcv
plot_mcmc_chains(x)               # diagnostics work as for the other models

# All four scenarios side by side
patchwork::wrap_plots(lapply(fits, plot_timing_MAP), ncol = 2)

# ---- 4. Variant with both rates inferred ------------------------------------
#
# fit(..., infer_mu = TRUE) infers omega AND mu_clock together. The ECA is
# pinned at the isolation (t_eca = 0), so the private clonal mutations of each
# sample measure the whole branch from the founder cell. The mutation counts
# only see the product omega * mu_clock, so omega is identified by the
# population-size penalties: N_min / N_max are needed for BOTH samples.
#
# Use this to check whether a literature-grade mu_clock (a few mutations per
# genome per division, i.e. mu_clock of order 1e-10 to 1e-9 per bp) is
# compatible with the observed counts and the measured expansion.

parameters_free = data.frame(
  Name  = c("omega_alpha", "omega_beta",          # gamma prior on omega: mean 0.5 /day
            "mu_clock_alpha", "mu_clock_beta",    # gamma prior on mu_clock: mean 1e-9, CV 0.5
            "N_min", "N_max",                     # first sample
            "N_min", "N_max",                     # second sample
            "phi_clock", "phi_gcv", "rho_gcv_alpha", "rho_gcv_beta"),
  Value = c(4, 8,
            4, 4 / 1e-9,
            1e6, 1e7,
            1e6, 1e7,
            0.01, 0.01, 16, 4),
  Index = c(NA, NA, NA, NA, "Primary", "Primary", "Relapse", "Relapse", NA, NA, NA, NA)
)

x_free = init(
  mutations = mutations[["CG"]],
  parameters = parameters_free,
  samples = samples,
  therapies = gcv_exposure[["CG"]],
  sample_name = "Colony CG (free rates)"
)
fit_free = TOSCA::fit(x_free, model_name = "CellColonies", infer_mu = TRUE,
                      n_iterations = 2000, n_chains = 4, warm_up = 1000)

get_fit_summary(fit_free)
plot_prior_vs_posterior(fit_free)   # omega, mu_clock and rho_gcv
plot_expected_N(fit_free)           # dashed lines: the N_min / N_max given as input
plot_timing_MAP(fit_free)
