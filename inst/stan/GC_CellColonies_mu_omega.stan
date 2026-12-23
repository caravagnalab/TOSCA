// Free-rates version of the GC model: BOTH the division rate omega and the
// clock-like mutation rate mu_clock are inferred, with gamma priors
// ("omega_alpha" / "omega_beta" and "mu_clock_alpha" / "mu_clock_beta").
// mu_clock is sampled on the 1e-9 scale for numerical stability.
//
// The ECA is pinned at the single-cell isolation (t_eca = 0): both lineages
// descend from the founder cell, so the private clonal mutations of each
// sample measure the whole branch from the founder onwards.
//
// Identifiability: the mutation counts only see the product omega * mu_clock,
// so omega is identified by the two population-size penalties (one at S1, one
// at S2) and mu_clock follows. Both penalties are therefore required here,
// unlike in the other variants where only the one at S2 is used.
//
// Scenario G>C : GCV (0 -> S1) then DMSO (S1 -> S2)
// The relapse lineage stops accumulating GCV-signature mutations at t_seed
// (expected ~ S1, left free so that its recovery validates the model).
//   m_clock_primary ~ NB( lambda_clock * (t_mrca_primary - t_eca) )
//   m_gcv_primary   ~ NB( lambda_gcv   * (t_mrca_primary - t_eca) )
//   m_clock_relapse ~ NB( lambda_clock * (t_mrca_relapse - t_eca) )
//   m_gcv_relapse   ~ NB( lambda_gcv   * (t_seed - t_eca) )
// rho_gcv is identified by the primary (m_gcv_primary / m_clock_primary).
data{
  int<lower=0> m_clock_primary;
  int<lower=0> m_gcv_primary;
  int<lower=0> m_clock_relapse;
  int<lower=0> m_gcv_relapse;

  real<lower=0> l_diploid;

  // gamma prior on the division rate omega (per day)
  real<lower=0> omega_alpha;
  real<lower=0> omega_beta;

  // gamma prior on mu_clock (per bp per division)
  real<lower=0> mu_clock_alpha;
  real<lower=0> mu_clock_beta;

  real<lower=0> rho_gcv_alpha;
  real<lower=0> rho_gcv_beta;

  real<lower=0> Sample_1;
  real<lower=Sample_1> Sample_2;

  real<lower=0> N_min_S1;
  real<lower=N_min_S1> N_max_S1;
  real<lower=0> N_min_S2;
  real<lower=N_min_S2> N_max_S2;

  real<lower=0> phi_clock;
  real<lower=0> phi_gcv;
}

transformed data{
  real shape_clock = 1 / phi_clock;
  real shape_gcv = 1 / phi_gcv;
  real eps = 0.1;
  real mu_scale = 1e-9;
  real t_eca = 0;                    // ECA pinned at the single-cell isolation
}

parameters{
  real<lower=t_eca, upper=Sample_1> t_mrca_primary;
  real<lower=t_eca, upper=Sample_2> t_seed;
  real<lower=t_seed, upper=Sample_2> t_mrca_relapse;

  real<lower=0> mu_clock_scaled;
  real<lower=0> omega;
  real<lower=0> rho_gcv;
}

transformed parameters{
  real<lower=0> mu_clock = mu_clock_scaled * mu_scale;
  real<lower=0> delta_t_primary = t_mrca_primary - t_eca;
  real<lower=0> delta_t_relapse = t_mrca_relapse - t_eca;
  real<lower=0> delta_t_gcv_relapse = t_seed - t_eca;   // time spent in GCV
  real<lower=0> mu_gcv = rho_gcv * mu_clock;
  real<lower=0> lambda_clock = 2 * l_diploid * omega * mu_clock;
  real<lower=0> lambda_gcv = 2 * l_diploid * omega * mu_gcv;
}

model{
  // Priors
  omega ~ gamma(omega_alpha, omega_beta);
  mu_clock_scaled ~ gamma(mu_clock_alpha, mu_clock_beta * mu_scale);
  rho_gcv ~ gamma(rho_gcv_alpha, rho_gcv_beta);
  t_mrca_primary ~ uniform(t_eca, Sample_1);
  t_seed ~ uniform(t_eca, Sample_2);
  t_mrca_relapse ~ uniform(t_seed, Sample_2);

  // Likelihood
  m_clock_primary ~ neg_binomial_2(lambda_clock * delta_t_primary + eps, shape_clock);
  m_gcv_primary   ~ neg_binomial_2(lambda_gcv   * delta_t_primary + eps, shape_gcv);
  m_clock_relapse ~ neg_binomial_2(lambda_clock * delta_t_relapse + eps, shape_clock);
  m_gcv_relapse   ~ neg_binomial_2(lambda_gcv * delta_t_gcv_relapse + eps, shape_gcv);

  // Population-size penalties: N(S) ~ Exp(rate = exp(-omega * (S - t_mrca)))
  // log P(N_min < N < N_max) = log( exp(-r N_min) - exp(-r N_max) )
  {
    real r_primary = exp(-omega * (Sample_1 - t_mrca_primary));
    real r_relapse = exp(-omega * (Sample_2 - t_mrca_relapse));
    target += log_diff_exp(-r_primary * N_min_S1, -r_primary * N_max_S1);
    target += log_diff_exp(-r_relapse * N_min_S2, -r_relapse * N_max_S2);
  }
}

generated quantities{
  int<lower=0> m_clock_primary_rep = neg_binomial_2_rng(lambda_clock * delta_t_primary + eps, shape_clock);
  int<lower=0> m_gcv_primary_rep   = neg_binomial_2_rng(lambda_gcv   * delta_t_primary + eps, shape_gcv);
  int<lower=0> m_clock_relapse_rep = neg_binomial_2_rng(lambda_clock * delta_t_relapse + eps, shape_clock);
  int<lower=0> m_gcv_relapse_rep   = neg_binomial_2_rng(lambda_gcv * delta_t_gcv_relapse + eps, shape_gcv);
  real N_primary_rep = exponential_rng(exp(-omega * (Sample_1 - t_mrca_primary)));
  real N_relapse_rep = exponential_rng(exp(-omega * (Sample_2 - t_mrca_relapse)));
}
