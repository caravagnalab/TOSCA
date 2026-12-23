// ---------------------------------------------------------------------------
// Single-branch model with free rates -- scenario C>C : DMSO from day 0 to S2.
//
// Only the mutations PRIVATE TO THE CLONE SEQUENCED AT SAMPLE 2 are modelled,
// i.e. those on the branch between the ECA and the MRCA of the clone (t_mrca).
// Nothing of the first sample's own private mutations is used: S1 enters only
// as a colony-size observation.
//
// The ECA is pinned at the single-cell isolation (t_eca = 0), as in the
// two-branch "mu_omega" models: the private mutations of the S2 clone are taken
// to measure the whole history from the founding cell onwards.
//
//   m_clock ~ NB( 2 * l_diploid * omega * mu_clock * (t_mrca - t_eca) )
//
// Both omega and mu_clock are inferred, with gamma priors. mu_clock is sampled
// on the 1e-9 scale for numerical stability.
//
// Identifiability, in order:
//   * the colony-size penalty at S1 is anchored at day 0 as well, so it reads
//     omega * Sample_1 ~ log(N_S1) and pins omega on its own, without
//     involving any inferred time;
//   * the clone-size penalty at S2 then fixes t_mrca through
//     omega * (Sample_2 - t_mrca) ~ log(N_S2);
//   * with omega and t_mrca both pinned, the mutation count is left to
//     determine mu_clock alone. There is no slack: a disagreement between the
//     prior on mu_clock and the observed count shows up as a posterior pulling
//     away from the prior, instead of being absorbed by a free t_eca.
// Both penalties are therefore required: this is why they have no on/off flag.
// ---------------------------------------------------------------------------
data{
  int<lower=0> m_clock;             // private clock-like mutations of the S2 clone

  real<lower=0> l_diploid;          // callable diploid genome (bp); real, an int overflows above 2.1e9

  // gamma prior on the division rate omega (per day)
  real<lower=0> omega_alpha;
  real<lower=0> omega_beta;

  // gamma prior on mu_clock (per bp per division)
  real<lower=0> mu_clock_alpha;
  real<lower=0> mu_clock_beta;

  real<lower=0> Sample_1;           // day of the first sample
  real<lower=Sample_1> Sample_2;    // day of the second sample

  // cells of the WHOLE COLONY at Sample_1 (grown from one cell at day 0)
  real<lower=0> N_min_S1;
  real<lower=N_min_S1> N_max_S1;
  // cells of the S2 CLONE at Sample_2 (the descendants of t_mrca)
  real<lower=0> N_min_S2;
  real<lower=N_min_S2> N_max_S2;

  real<lower=0> phi_clock;          // negative-binomial overdispersion
}

transformed data{
  real shape_clock = 1 / phi_clock;
  real eps = 0.1;                   // keeps the mean away from 0 when t_mrca -> t_eca
  real mu_scale = 1e-9;
  real t_eca = 0;                   // ECA pinned at the single-cell isolation
}

parameters{
  real<lower=t_eca, upper=Sample_2> t_mrca;

  real<lower=0> mu_clock_scaled;
  real<lower=0> omega;
}

transformed parameters{
  real<lower=0> mu_clock = mu_clock_scaled * mu_scale;
  real<lower=0> delta_t = t_mrca - t_eca;
  real<lower=0> lambda_clock = 2 * l_diploid * omega * mu_clock;   // mutations per day
  real<lower=0> mean_clock = lambda_clock * delta_t + eps;
}

model{
  // Priors
  omega ~ gamma(omega_alpha, omega_beta);
  mu_clock_scaled ~ gamma(mu_clock_alpha, mu_clock_beta * mu_scale);
  t_mrca ~ uniform(t_eca, Sample_2);

  // Likelihood
  m_clock ~ neg_binomial_2(mean_clock, shape_clock);

  // Cell-number penalties: N ~ Exp(rate = exp(-omega * elapsed))
  // log P(N_min < N < N_max) = log_diff_exp(-r * N_min, -r * N_max)
  {
    real r_colony = exp(-omega * Sample_1);                 // whole colony, from day 0
    real r_clone = exp(-omega * (Sample_2 - t_mrca));       // S2 clone, from its MRCA
    target += log_diff_exp(-r_colony * N_min_S1, -r_colony * N_max_S1);
    target += log_diff_exp(-r_clone * N_min_S2, -r_clone * N_max_S2);
  }
}

generated quantities{
  int<lower=0> m_clock_rep = neg_binomial_2_rng(mean_clock, shape_clock);

  // Expected number of cells (mean of the exponential used in the penalties)
  real N_colony_S1 = exp(omega * Sample_1);             // whole colony at Sample_1
  real N_colony_S2 = exp(omega * Sample_2);             // whole colony at Sample_2
  real N_clone_S2 = exp(omega * (Sample_2 - t_mrca));   // S2 clone at Sample_2

  // One draw each, i.e. what the penalties actually compare with the counted cells
  real N_colony_S1_rep = exponential_rng(exp(-omega * Sample_1));
  real N_clone_S2_rep = exponential_rng(exp(-omega * (Sample_2 - t_mrca)));

  real doubling_time = log(2) / omega;                  // days
  real n_divisions = omega * delta_t;                   // divisions along the private branch

  real log_lik = neg_binomial_2_lpmf(m_clock | mean_clock, shape_clock);
}
