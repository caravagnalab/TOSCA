// Clonal structure M2 (ECA = MRCA of the first sample), all scenarios.
// See figures/clonal_model_2.svg. A single cell isolated at t0 = 0 founds the
// first culture; its descendants share the ECA, which is also the MRCA of the
// first sample, so the first sample has no private clonal mutations. The cell
// picked at Sample_1 founds the second culture.
// g1 / g2 = 1 if the medium before / after Sample_1 is mutagenic (GCV).
// Lineage of the picked cell: ECA -> Sample_1 in medium 1, Sample_1 -> MRCA
// of the second sample in medium 2:
//   m_clock_relapse ~ NB( lambda_clock * (t_mrca_relapse - t_eca) )
//   m_gcv_relapse   ~ NB( lambda_gcv * [g1 (Sample_1 - t_eca) + g2 (t_mrca_relapse - Sample_1)] )
// Optional truncal GCV mutations (g1 = 1): accumulated between the isolation
// and the ECA. The clock-like truncal ones are not used: they include the
// mutations of the founder cell before the isolation.
//   m_gcv_truncal   ~ NB( lambda_gcv * t_eca )
// Cell numbers: N(Sample_1) grows from the ECA (optional penalty),
// N(Sample_2) from the MRCA of the second sample.
// mu_clock and omega both inferred (gamma priors).
data{
  int<lower=0, upper=1> g1;
  int<lower=0, upper=1> g2;
  int<lower=0> m_clock_relapse;
  int<lower=0> m_gcv_relapse;        // ignored when g1 = g2 = 0
  int<lower=0, upper=1> use_gcv_truncal;
  int<lower=0> m_gcv_truncal;        // ignored when use_gcv_truncal = 0

  real<lower=0> l_diploid;
  real<lower=0> mu_clock_alpha;     // gamma prior on mu_clock (per bp per division)
  real<lower=0> mu_clock_beta;
  real<lower=0> omega_alpha;        // gamma prior on the division rate omega (per day)
  real<lower=0> omega_beta;
  real<lower=0> rho_gcv_alpha;      // gamma prior on rho_gcv = mu_gcv / mu_clock
  real<lower=0> rho_gcv_beta;

  real<lower=0> Sample_1;
  real<lower=Sample_1> Sample_2;

  real<lower=0> N_min;               // cell number range at Sample_2
  real<lower=N_min> N_max;
  int<lower=0, upper=1> use_N_primary;
  real<lower=0> N_min_primary;       // cell number range at Sample_1 (optional)
  real<lower=N_min_primary> N_max_primary;

  real<lower=0> phi_clock;
  real<lower=0> phi_gcv;
}

transformed data{
  real shape_clock = 1 / phi_clock;
  real shape_gcv = 1 / phi_gcv;
  real eps = 0.1;
  real mu_scale = 1e-9;             // mu_clock is sampled on the 1e-9 scale
}

parameters{
  real<lower=0, upper=Sample_1> t_eca;
  real<lower=Sample_1, upper=Sample_2> t_mrca_relapse;
  real<lower=0> mu_clock_scaled;
  real<lower=0> omega;
  real<lower=0> rho_gcv;
}

transformed parameters{
  real<lower=0> mu_clock = mu_clock_scaled * mu_scale;
  real<lower=0> mu_gcv = rho_gcv * mu_clock;
  real<lower=0> lambda_clock = 2 * l_diploid * omega * mu_clock;
  real<lower=0> lambda_gcv = 2 * l_diploid * omega * mu_gcv;
  real<lower=0> delta_t_relapse = t_mrca_relapse - t_eca;
  real<lower=0> delta_t_gcv_relapse = g1 * (Sample_1 - t_eca) + g2 * (t_mrca_relapse - Sample_1);
  real<lower=0> delta_t_truncal = t_eca;               // t_eca - t0, t0 = 0
}

model{
  // Priors
  mu_clock_scaled ~ gamma(mu_clock_alpha, mu_clock_beta * mu_scale);
  omega ~ gamma(omega_alpha, omega_beta);
  rho_gcv ~ gamma(rho_gcv_alpha, rho_gcv_beta);
  t_eca ~ uniform(0, Sample_1);
  t_mrca_relapse ~ uniform(Sample_1, Sample_2);

  // Likelihood
  m_clock_relapse ~ neg_binomial_2(lambda_clock * delta_t_relapse + eps, shape_clock);
  if (g1 + g2 > 0)
    m_gcv_relapse ~ neg_binomial_2(lambda_gcv * delta_t_gcv_relapse + eps, shape_gcv);
  if (use_gcv_truncal == 1)
    m_gcv_truncal ~ neg_binomial_2(lambda_gcv * delta_t_truncal + eps, shape_gcv);

  // Population-size penalty at Sample_2, from the MRCA of the second sample
  {
    real r = exp(-omega * (Sample_2 - t_mrca_relapse));
    target += log_diff_exp(-r * N_min, -r * N_max);
  }
  // Population-size penalty at Sample_1, from the ECA (= MRCA of the first sample)
  if (use_N_primary == 1) {
    real r1 = exp(-omega * (Sample_1 - t_eca));
    target += log_diff_exp(-r1 * N_min_primary, -r1 * N_max_primary);
  }
}

generated quantities{
  int<lower=0> m_clock_relapse_rep = neg_binomial_2_rng(lambda_clock * delta_t_relapse + eps, shape_clock);
  int<lower=0> m_gcv_relapse_rep = neg_binomial_2_rng(lambda_gcv * delta_t_gcv_relapse + eps, shape_gcv);
  int<lower=0> m_gcv_truncal_rep = neg_binomial_2_rng(lambda_gcv * delta_t_truncal + eps, shape_gcv);
  real N_relapse_rep = exponential_rng(exp(-omega * (Sample_2 - t_mrca_relapse)));
  real N_primary_rep = exponential_rng(exp(-omega * (Sample_1 - t_eca)));
}
