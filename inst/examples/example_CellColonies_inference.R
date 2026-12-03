# Example: inference on a cell-colony experiment with truncal mutations and
# both rates (clock-like mutation rate mu_clock and division rate omega)
# inferred.
#
# Design: a single cell is isolated at day 0 and grown in DMSO ("C") or GCV
# ("G"); at day 40 one cell is picked and expanded for 32 more days in DMSO or
# GCV. Here: scenario G > C (GCV, then DMSO).
#
# Mutation groups used by the model:
#   truncal   clonal in both samples: accumulated from the isolation to the ECA
#   primary   private clonal mutations of the first sample (ECA -> MRCA primary)
#   relapse   private clonal mutations of the second sample (ECA -> MRCA relapse)
# each split into clock-like and, for the periods in GCV, GCV-signature.
#
# Run from the package folder with:
#   devtools::load_all(); source("inst/examples/example_CellColonies_inference.R")

library(TOSCA)
library(dplyr)

# ---- 1. Samples and medium --------------------------------------------------

isolation = "2025-01-01"   # day 0: single-cell isolation (time origin)
sample_1  = "2025-02-10"   # day 40: first sample, a cell is picked and re-plated
sample_2  = "2025-03-14"   # day 72: second sample

samples = data.frame(
  Name = c("Isolation", "Primary", "Relapse"),
  Date = c(isolation, sample_1, sample_2)
)

# Exposure to the mutagenic medium (Class "Mutagenic"); the scenario is read
# off these periods. G > C: GCV from the isolation to the first sample.
therapies = data.frame(Name = "GCV", Class = "Mutagenic", Start = isolation, End = sample_1)
# Other scenarios:
#   C > C  therapies = NULL
#   G > G  data.frame(Name = "GCV", Class = "Mutagenic", Start = isolation, End = sample_2)
#   C > G  data.frame(Name = "GCV", Class = "Mutagenic", Start = sample_1,  End = sample_2)

# ---- 2. Mutation counts -----------------------------------------------------

# One row per group. Length / Karyotype: the diploid genome on which the
# mutations are counted. Types:
#   "clock-like truncal", "clock-like primary", "clock-like relapse"
#   "<drug> truncal", "<drug> primary", "<drug> relapse"   (drug = therapy Name)
# The "<drug> truncal" row is needed only when the first medium is GCV (GG, GC);
# "<drug> primary" likewise; "<drug> relapse" whenever GCV is used.
mutations = data.frame(
  Name = c("SBS1/5 truncal", "SBS1/5 primary", "SBS1/5 relapse",
           "SBS-GCV truncal", "SBS-GCV primary", "SBS-GCV relapse"),
  Length = 3e9,
  Karyotype = "1:1",
  Type = c("clock-like truncal", "clock-like primary", "clock-like relapse",
           "GCV truncal", "GCV primary", "GCV relapse"),
  Value = c(58, 128, 145,
            84, 194, 249)
)

# ---- 3. Priors and constants ------------------------------------------------

# Gamma(alpha, beta) (shape / rate) with a given mean and coefficient of variation
gamma_prior = function(mean, cv){
  alpha = 1 / cv^2
  c(alpha = alpha, beta = alpha / mean)
}

# Division rate omega (per day): from the doubling time of the line,
# omega = log(2) / doubling time. Here ~1 day, CV 0.2. The mutation counts
# only see the product omega * mu_clock, so this prior (or the one on mu_clock)
# should carry real information: with two vague priors the two rates are not
# separated by the data.
omega_prior = gamma_prior(mean = log(2) / 1, cv = 0.2)

# Clock-like mutation rate (per bp per division): mean 1e-9, CV 0.7
# (shape 2, 90% interval ~ 1.8e-10 - 2.4e-9: about one order of magnitude).
mu_prior = gamma_prior(mean = 1e-9, cv = 0.7)

# rho_gcv = mu_gcv / mu_clock. Identified by the GCV / clock ratio of the
# primary in GG and GC; in CG it is not, so use the GG / GC posterior there.
rho_prior = gamma_prior(mean = 2, cv = 0.5)

parameters = data.frame(
  Name  = c("mu_clock_alpha", "mu_clock_beta",
            "omega_alpha", "omega_beta",
            "rho_gcv_alpha", "rho_gcv_beta",
            "N_min", "N_max",          # cells at the first sample (optional)
            "N_min", "N_max",          # cells at the second sample
            "phi_clock", "phi_gcv"),   # negative-binomial overdispersion
  Value = c(mu_prior[["alpha"]], mu_prior[["beta"]],
            omega_prior[["alpha"]], omega_prior[["beta"]],
            rho_prior[["alpha"]], rho_prior[["beta"]],
            1e6, 1e7,
            1e6, 1e7,
            0.01, 0.01),
  # Index of N_min / N_max = the sample's Name in 'samples'
  Index = c(NA, NA, NA, NA, NA, NA, "Primary", "Primary", "Relapse", "Relapse", NA, NA)
)

# ---- 4. Fit -----------------------------------------------------------------

x = init(
  mutations = mutations,
  parameters = parameters,
  samples = samples,
  therapies = therapies,
  sample_name = "Colony GC"
)
get_colony_scenario(x)   # "GC"

fit_tr = TOSCA::fit(
  x,
  model_name = "CellColonies",
  infer_mu_clock = TRUE,    # mu_clock and omega both inferred
  truncal = TRUE,           # use the truncal mutations (isolation -> ECA)
  n_iterations = 4000,
  warm_up = 2000,
  n_chains = 4,
  adapt_delta = 0.95
)

# Same data without the truncal mutations, for comparison
fit_base = TOSCA::fit(
  x,
  model_name = "CellColonies",
  infer_mu_clock = TRUE,
  truncal = FALSE,
  n_iterations = 4000,
  warm_up = 2000,
  n_chains = 4,
  adapt_delta = 0.95
)

# ---- 5. Results -------------------------------------------------------------

# Posterior summaries: timings in days from the isolation, rates per day / per bp per division
summary_tr = get_fit_summary(fit_tr)
print(summary_tr %>% filter(!startsWith(variable, "m_")))

# Medium switch and MRCAs in days from the first sample
days_from(fit_tr, parameter = "t_seed", from = sample_1)
days_from(fit_tr, parameter = "t_mrca_relapse", from = sample_1)

# With vs without truncal mutations: width of the 90% intervals
compare = bind_rows(
  get_fit_summary(fit_base) %>% mutate(model = "base"),
  summary_tr %>% mutate(model = "truncal")
) %>%
  filter(!startsWith(variable, "m_")) %>%
  mutate(ci90_width = q95 - q5) %>%
  select(model, variable, median, q5, q95, ci90_width)
print(compare %>% arrange(variable, model), n = Inf)

# Plots
plot_timing(fit_tr)               # timing posteriors on the experiment timeline
plot_timing_MAP(fit_tr)           # half-violins with MAP and 90% interval
plot_prior_vs_posterior(fit_tr)   # omega, mu_clock, rho_gcv: how much the data moved the priors
plot_ppc(fit_tr)                  # posterior predictive checks (truncal included)
plot_expected_N(fit_tr)           # implied cell numbers at the samples
plot_mcmc_chains(fit_tr)          # diagnostics
plot_pairs(fit_tr)                # omega vs mu_clock: expect a ridge (only the product is measured)

patchwork::wrap_plots(plot_timing_MAP(fit_base), plot_timing_MAP(fit_tr), ncol = 1)
