// Truncal version (mu_clock and omega inferred, gamma priors).
// Adds the truncal mutations: clonal in both samples, accumulated by the
// isolated cell's lineage between the isolation (t0 = 0) and the ECA, under
// the first medium (DMSO).
//   m_clock_truncal ~ NB( lambda_clock * (t_eca - t0) )
//
// Inferred mutation rate version of the CC model: both the clock-like mutation
// rate mu_clock (per bp per division) and the division rate omega (per day) are
// inferred, each with a gamma prior. The counts only see their product
// (lambda = 2 l omega mu); omega is also constrained by the cell number at S2.
// mu_clock is sampled on the 1e-9 scale for numerical stability.
// Scenario C>C : DMSO (0 -> S1) then DMSO (S1 -> S2)
// Only clock-like mutations accumulate on both branches.
//   m_clock_primary ~ NB( lambda_clock * (t_mrca_primary - t_eca) )
//   m_clock_relapse ~ NB( lambda_clock * (t_mrca_relapse - t_eca) )
data{
  int<lower=0> m_clock_truncal;     // shared clonal mutations, t0 -> ECA
  // private clonal mutations of each sample
  int<lower=0> m_clock_primary;
  int<lower=0> m_clock_relapse;

  // constants
  real<lower=0> l_diploid;
  real<lower=0> omega_alpha;        // gamma prior on the division rate omega (per day)
  real<lower=0> omega_beta;
  real<lower=0> mu_clock_alpha;     // gamma prior on mu_clock (per bp per division)
  real<lower=0> mu_clock_beta;


  // sampling times (days from single-cell isolation)
  real<lower=0> Sample_1;
  real<lower=Sample_1> Sample_2;

  // cell number range at Sample_2
  real<lower=0> N_min;
  real<lower=N_min> N_max;
  // cell number range at Sample_1 (optional: use_N_primary = 0 skips the penalty)
  int<lower=0, upper=1> use_N_primary;
  real<lower=0> N_min_primary;
  real<lower=N_min_primary> N_max_primary;

  // overdispersion (0 -> Poisson)
  real<lower=0> phi_clock;
}

transformed data{
  real shape_clock = 1 / phi_clock;  // NB "precision" parameter
  real eps = 0.1;                    // keeps the NB mean > 0 when delta_t -> 0
  real mu_scale = 1e-9;
}

parameters{
  real<lower=0, upper=Sample_1> t_eca;
  real<lower=t_eca, upper=Sample_1> t_mrca_primary;
  real<lower=t_eca, upper=Sample_2> t_mrca_relapse;

  real<lower=0> mu_clock_scaled;
  real<lower=0> omega;
}

transformed parameters{
  real<lower=0> mu_clock = mu_clock_scaled * mu_scale;
  real<lower=0> delta_t_primary = t_mrca_primary - t_eca;
  real<lower=0> delta_t_truncal = t_eca;               // t_eca - t0, t0 = 0
  real<lower=0> delta_t_relapse = t_mrca_relapse - t_eca;
  real<lower=0> lambda_clock = 2 * l_diploid * omega * mu_clock;
}

model{
  // Priors
  mu_clock_scaled ~ gamma(mu_clock_alpha, mu_clock_beta * mu_scale);
  omega ~ gamma(omega_alpha, omega_beta);
  t_eca ~ uniform(0, Sample_1);
  t_mrca_primary ~ uniform(t_eca, Sample_1);
  t_mrca_relapse ~ uniform(t_eca, Sample_2);

  // Likelihood
  m_clock_truncal ~ neg_binomial_2(lambda_clock * delta_t_truncal + eps, shape_clock);
  m_clock_primary ~ neg_binomial_2(lambda_clock * delta_t_primary + eps, shape_clock);
  m_clock_relapse ~ neg_binomial_2(lambda_clock * delta_t_relapse + eps, shape_clock);

  // Population-size penalty: N(Sample_2) ~ Exp(rate = exp(-omega * (Sample_2 - t_mrca_relapse)))
  // log P(N_min < N < N_max) = log( exp(-r N_min) - exp(-r N_max) )
  {
    real r = exp(-omega * (Sample_2 - t_mrca_relapse));
    target += log_diff_exp(-r * N_min, -r * N_max);
  }
  // Population-size penalty at Sample_1, from the primary MRCA:
  // N(Sample_1) ~ Exp(rate = exp(-omega * (Sample_1 - t_mrca_primary)))
  if (use_N_primary == 1) {
    real r1 = exp(-omega * (Sample_1 - t_mrca_primary));
    target += log_diff_exp(-r1 * N_min_primary, -r1 * N_max_primary);
  }
}

generated quantities{
  int<lower=0> m_clock_truncal_rep = neg_binomial_2_rng(lambda_clock * delta_t_truncal + eps, shape_clock);
  int<lower=0> m_clock_primary_rep = neg_binomial_2_rng(lambda_clock * delta_t_primary + eps, shape_clock);
  int<lower=0> m_clock_relapse_rep = neg_binomial_2_rng(lambda_clock * delta_t_relapse + eps, shape_clock);
  real N_relapse_rep = exponential_rng(exp(-omega * (Sample_2 - t_mrca_relapse)));
  real N_primary_rep = exponential_rng(exp(-omega * (Sample_1 - t_mrca_primary)));
}
