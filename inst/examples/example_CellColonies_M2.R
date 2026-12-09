# Example: CellColonies inference with clonal structure M2 (ECA = MRCA of the
# first sample).
#
# Clonal structures (figures/clonal_models_all.svg):
#   M1  the ECA and the MRCA of the first sample are distinct cells: the first
#       sample has private clonal mutations (the original model, default)
#   M2  the ECA is the MRCA of the first sample: no private clonal mutations
#       in the first sample. The second sample descends from the single cell
#       picked at the first sample; its private clonal mutations accumulate
#       from the ECA to its MRCA, in the first medium up to the pick and in the
#       second medium after it.
# Choose between the two from the multivariate VAF: M2 when no cluster is
# clonal (VAF ~ 1/2) in the first sample and absent from the second one.
#
# Counts for M2:
#   "clock-like relapse", "<drug> relapse": private clonal mutations of the
#     second sample (VAF ~ 1/2 there, absent from the first sample, plus the
#     few with VAF ~ 1/2 in the second sample and low VAF in the first one),
#     split by signature (clock-like vs mutagenic medium)
#   "<drug> truncal" (optional, scenarios GG / GC): clonal in both samples
#     and attributed to the mutagenic-medium signature. The clock-like
#     truncal mutations are not used: they include the history of the
#     founder cell before the isolation.
#
# Run from the package folder with:
#   devtools::load_all(); source("inst/examples/example_CellColonies_M2.R")

library(TOSCA)
library(dplyr)

isolation = "2025-01-01"   # day 0: single-cell isolation (time origin)
sample_1  = "2025-02-10"   # day 40: first sample, a cell is picked and re-plated
sample_2  = "2025-03-14"   # day 72: second sample

samples = data.frame(
  Name = c("Isolation", "Sample 1", "Sample 2"),
  Date = c(isolation, sample_1, sample_2)
)

# Scenario G > C: GCV from the isolation to the first sample
therapies = data.frame(Name = "GCV", Class = "Mutagenic", Start = isolation, End = sample_1)

mutations = data.frame(
  Name = c("clock S2", "GCV S2", "GCV truncal"),
  Length = 2.2e9,                     # diploid genome on which the mutations are counted
  Karyotype = "1:1",
  Type = c("clock-like relapse", "GCV relapse", "GCV truncal"),
  Value = c(9, 99, 4)
)

# Gamma(alpha, beta) (shape / rate) with a given mean and coefficient of variation
gamma_prior = function(mean, cv){ alpha = 1 / cv^2; c(alpha = alpha, beta = alpha / mean) }
omega_prior = gamma_prior(mean = 0.44, cv = 0.08)      # division rate per day, from the growth curves
rho_prior = gamma_prior(mean = 10, cv = 0.3)           # mu_gcv / mu_clock

parameters = data.frame(
  Name  = c("mu_clock_alpha", "mu_clock_beta",
            "omega_alpha", "omega_beta",
            "rho_gcv_alpha", "rho_gcv_beta",
            "N_min", "N_max",          # cells at the first sample: grow from the ECA
            "N_min", "N_max",          # cells at the second sample: grow from its MRCA
            "phi_clock", "phi_gcv"),
  Value = c(0.5, 2.27e8,                # mu_clock: median 1e-9, long tail towards low values
            omega_prior[["alpha"]], omega_prior[["beta"]],
            rho_prior[["alpha"]], rho_prior[["beta"]],
            5e7, 2e8,
            2e6, 6e6,
            0.01, 0.01),
  Index = c(NA, NA, NA, NA, NA, NA, "Sample 1", "Sample 1", "Sample 2", "Sample 2", NA, NA)
)

x = init(mutations = mutations, parameters = parameters, samples = samples,
         therapies = therapies, sample_name = "Colony GC")

fit_M2 = TOSCA::fit(
  x,
  model_name = "CellColonies",
  clonal_structure = "M2",
  infer_mu_clock = TRUE,
  truncal = TRUE,               # GCV truncal mutations (isolation -> ECA)
  n_iterations = 2000,
  warm_up = 1000,
  n_chains = 4,
  adapt_delta = 0.95
)

get_fit_summary(fit_M2) %>% filter(!startsWith(variable, "m_"))
plot_timing(fit_M2)
plot_timing_MAP(fit_M2)
plot_ppc(fit_M2)
plot_expected_N(fit_M2)
plot_prior_vs_posterior(fit_M2)
