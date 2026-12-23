// ---------------------------------------------------------------------------
// Single-branch model with free rates -- scenario G>C : GCV (0 -> t_switch)
// then DMSO (t_switch -> Sample_2). t_switch is the day the medium was changed,
// i.e. Sample_1 in this experiment, and it is INFERRED so that recovering it
// works as a validation check.
//
// Same branch as the C>C model (t_eca -> t_mrca, the mutations private to the
// clone sequenced at Sample_2). Clock-like mutations accumulate along all of
// it, GCV-signature ones only along the part that lies before t_switch.
//
//   delta_t     = t_mrca - t_eca
//   delta_t_gcv = max(min(t_mrca, t_switch) - t_eca, 0)
//   m_clock ~ NB( 2 * l_diploid * omega * mu_clock * delta_t )
//   m_gcv   ~ NB( 2 * l_diploid * omega * mu_gcv   * delta_t_gcv )
//
// If the MRCA falls before the switch the two counts span the same interval and
// only their ratio identifies rho_gcv, and t_switch is not identified at all:
// its posterior is the prior truncated at t_mrca, which switch_after_mrca flags.
// If it falls after, the GCV count dates the switch along the branch.
//
// t_switch is not a genealogical time: it is the date you changed the medium.
// With switch_in_branch = 1 (default) it is searched only inside the branch,
// uniform on [t_eca, t_mrca]: always identified, but the assumption that the
// switch falls on the branch is imposed rather than tested. With
// switch_in_branch = 0 it is uniform on [t_switch_min, t_switch_max].
//
// The ECA is pinned at the single-cell isolation (t_eca = 0), as in the
// two-branch "mu_omega" models.
//
// Both omega and mu_clock are inferred, with gamma priors; see the C>C model
// for how the two cell-number penalties pin omega and t_mrca, leaving the
// mutation count to determine mu_clock with no slack.
// ---------------------------------------------------------------------------
data{
  int<lower=0> m_clock;             // private clock-like mutations of the S2 clone
  int<lower=0> m_gcv;               // private GCV-signature mutations of the S2 clone

  real<lower=0> l_diploid;          // callable diploid genome (bp); real, an int overflows above 2.1e9

  // gamma prior on the division rate omega (per day)
  real<lower=0> omega_alpha;
  real<lower=0> omega_beta;

  // gamma prior on mu_clock (per bp per division)
  real<lower=0> mu_clock_alpha;
  real<lower=0> mu_clock_beta;

  // gamma prior on rho_gcv = mu_gcv / mu_clock
  real<lower=0> rho_gcv_alpha;
  real<lower=0> rho_gcv_beta;

  real<lower=0> Sample_1;           // day of the first sample
  real<lower=Sample_1> Sample_2;    // day of the second sample

  // where to look for the medium change
  int<lower=0, upper=1> switch_in_branch;
  real<lower=0> t_switch_min;
  real<lower=t_switch_min, upper=Sample_2> t_switch_max;

  // cells of the WHOLE COLONY at Sample_1 (grown from one cell at day 0)
  real<lower=0> N_min_S1;
  real<lower=N_min_S1> N_max_S1;
  // cells of the S2 CLONE at Sample_2 (the descendants of t_mrca)
  real<lower=0> N_min_S2;
  real<lower=N_min_S2> N_max_S2;

  real<lower=0> phi_clock;          // negative-binomial overdispersion
  real<lower=0> phi_gcv;
}

transformed data{
  real shape_clock = 1 / phi_clock;
  real shape_gcv = 1 / phi_gcv;
  real eps = 0.1;                   // keeps the mean away from 0 when an interval closes
  real mu_scale = 1e-9;
  real t_eca = 0;                   // ECA pinned at the single-cell isolation
}

parameters{
  real<lower=t_eca, upper=Sample_2> t_mrca;
  real<lower=0, upper=1> switch_raw;   // not named t_* so that it stays out of the timing plots

  real<lower=0> mu_clock_scaled;
  real<lower=0> omega;
  real<lower=0> rho_gcv;
}

transformed parameters{
  real<lower=0> mu_clock = mu_clock_scaled * mu_scale;
  real<lower=0> delta_t = t_mrca - t_eca;
  real switch_lo = switch_in_branch == 1 ? t_eca : t_switch_min;
  real switch_hi = switch_in_branch == 1 ? t_mrca : t_switch_max;
  real t_switch = switch_lo + (switch_hi - switch_lo) * switch_raw;
  real<lower=0> delta_t_gcv = fmax(fmin(t_mrca, t_switch) - t_eca, 0);   // time under GCV
  real<lower=0> mu_gcv = rho_gcv * mu_clock;
  real<lower=0> lambda_clock = 2 * l_diploid * omega * mu_clock;   // mutations per day
  real<lower=0> lambda_gcv = 2 * l_diploid * omega * mu_gcv;
  real<lower=0> mean_clock = lambda_clock * delta_t + eps;
  real<lower=0> mean_gcv = lambda_gcv * delta_t_gcv + eps;
}

model{
  // Priors
  omega ~ gamma(omega_alpha, omega_beta);
  mu_clock_scaled ~ gamma(mu_clock_alpha, mu_clock_beta * mu_scale);
  rho_gcv ~ gamma(rho_gcv_alpha, rho_gcv_beta);
  t_mrca ~ uniform(t_eca, Sample_2);
  switch_raw ~ uniform(0, 1);   // -> t_switch uniform on [switch_lo, switch_hi]

  // Likelihood
  m_clock ~ neg_binomial_2(mean_clock, shape_clock);
  m_gcv ~ neg_binomial_2(mean_gcv, shape_gcv);

  // Cell-number penalties: N ~ Exp(rate = exp(-omega * elapsed))
  {
    real r_colony = exp(-omega * Sample_1);                 // whole colony, from day 0
    real r_clone = exp(-omega * (Sample_2 - t_mrca));       // S2 clone, from its MRCA
    target += log_diff_exp(-r_colony * N_min_S1, -r_colony * N_max_S1);
    target += log_diff_exp(-r_clone * N_min_S2, -r_clone * N_max_S2);
  }
}

generated quantities{
  int<lower=0> m_clock_rep = neg_binomial_2_rng(mean_clock, shape_clock);
  int<lower=0> m_gcv_rep = neg_binomial_2_rng(mean_gcv, shape_gcv);

  // Expected number of cells (mean of the exponential used in the penalties)
  real N_colony_S1 = exp(omega * Sample_1);             // whole colony at Sample_1
  real N_colony_S2 = exp(omega * Sample_2);             // whole colony at Sample_2
  real N_clone_S2 = exp(omega * (Sample_2 - t_mrca));   // S2 clone at Sample_2

  // One draw each, i.e. what the penalties actually compare with the counted cells
  real N_colony_S1_rep = exponential_rng(exp(-omega * Sample_1));
  real N_clone_S2_rep = exponential_rng(exp(-omega * (Sample_2 - t_mrca)));

  real doubling_time = log(2) / omega;                  // days
  real n_divisions = omega * delta_t;                   // divisions along the private branch
  real div_fraction_gcv = delta_t > 0 ? delta_t_gcv / delta_t : 0;   // share of the branch under GCV
  int mrca_after_switch = t_mrca > t_switch;
  // mass against the edge: the data would want the switch outside the branch
  int switch_at_upper_bound = switch_raw > 0.95;
  int switch_at_lower_bound = switch_raw < 0.05;
  // when this is ~1 the GCV count spans the whole branch and t_switch is not
  // identified: its posterior is just the prior truncated at t_mrca
  int switch_after_mrca = t_switch > t_mrca;

  real log_lik = neg_binomial_2_lpmf(m_clock | mean_clock, shape_clock)
               + neg_binomial_2_lpmf(m_gcv | mean_gcv, shape_gcv);
}
