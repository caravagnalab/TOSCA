// Fixed growth rate version of the CC model: omega is given as data
// (e.g. log(N) / (S2 - S1) from the measured cell count) and the clock-like
// mutation rate mu_clock (per bp per division) is inferred with a gamma prior.
// mu_clock is sampled on the 1e-9 scale for numerical stability.
// Scenario C>C : DMSO (0 -> S1) then DMSO (S1 -> S2)
// Only clock-like mutations accumulate on both branches.
//   m_clock_primary ~ NB( lambda_clock * (t_mrca_primary - t_eca) )
//   m_clock_relapse ~ NB( lambda_clock * (t_mrca_relapse - t_eca) )
data{
  // private clonal mutations (shared ones are excluded: they include pre-isolation history)
  int<lower=0> m_clock_primary;
  int<lower=0> m_clock_relapse;

  // constants
  real<lower=0> l_diploid;
  real<lower=0> omega_alpha;
  real<lower=0> omega_beta; // fixed division rate (per day)
  real<lower=0> mu_clock_alpha;     // gamma prior on mu_clock (per bp per division)
  real<lower=0> mu_clock_beta;


  // sampling times (days from single-cell isolation)
  real<lower=0> Sample_1;
  real<lower=Sample_1> Sample_2;

  // cell number range at Sample_2
  real<lower=0> N_min_S1;
  real<lower=N_min> N_max_S1;
  real<lower=0> N_min_S2;
  real<lower=N_min> N_max_S2;

  // overdispersion (0 -> Poisson)
  real<lower=0> phi_clock;
}

transformed data{
  real shape_clock = 1 / phi_clock;  // NB "precision" parameter
  real eps = 0.1;                    // keeps the NB mean > 0 when delta_t -> 0
  real mu_scale = 1e-9;
  real t_eca = 0;
}

parameters{
  //real<lower=0, upper=Sample_1> t_eca;
  real<lower=t_eca, upper=Sample_1> t_mrca_primary;
  real<lower=t_eca, upper=Sample_2> t_mrca_relapse;

  real<lower=0> mu_clock_scaled;
  real <lower=0> omega;
}

transformed parameters{
  real<lower=0> mu_clock = mu_clock_scaled * mu_scale;
  real<lower=0> delta_t_primary = t_mrca_primary - t_eca;
  real<lower=0> delta_t_relapse = t_mrca_relapse - t_eca;
  real<lower=0> lambda_clock = 2 * l_diploid * omega * mu_clock;
}

model{
  // Priors
  omega ~ gamma(omega_alpha, omega_beta)
  mu_clock_scaled ~ gamma(mu_clock_alpha, mu_clock_beta * mu_scale);
  //t_eca ~ uniform(0, Sample_1);
  t_mrca_primary ~ uniform(t_eca, Sample_1);
  t_mrca_relapse ~ uniform(t_eca, Sample_2);

  // Likelihood
  m_clock_primary ~ neg_binomial_2(lambda_clock * delta_t_primary + eps, shape_clock);
  m_clock_relapse ~ neg_binomial_2(lambda_clock * delta_t_relapse + eps, shape_clock);

  // Population-size penalty: N(Sample_2) ~ Exp(rate = exp(-omega * (Sample_2 - t_mrca_relapse)))
  // log P(N_min < N < N_max) = log( exp(-r N_min) - exp(-r N_max) )
  {
    real r = exp(-omega * (Sample_2 - t_mrca_relapse));
    target += log_diff_exp(-r * N_min_S2, -r * N_max_S2);

    real r1 = exp(-omega * (Sample_1 - t_mrca_primary));
    target += log_diff_exp(-r * N_min_S1, -r * N_max_S1);
  }
}

generated quantities{
  int<lower=0> m_clock_primary_rep = neg_binomial_2_rng(lambda_clock * delta_t_primary + eps, shape_clock);
  int<lower=0> m_clock_relapse_rep = neg_binomial_2_rng(lambda_clock * delta_t_relapse + eps, shape_clock);
  real N_relapse_rep = exponential_rng(exp(-omega * (Sample_2 - t_mrca_relapse)));
}
