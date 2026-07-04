# 3. Running the inference

## Running the inference

*See the
[Overview](https://caravagnalab.github.io/TOSCA/articles/0-overview.md)
vignette for the core idea and a glossary of the terms used below.*

Once all inputs are in place and the TOSCA object has been correctly
initialised, the inference is launched with a single call to
[`fit()`](https://caravagnalab.github.io/TOSCA/reference/fit.md). The
function takes the TOSCA object as input and populates its inference
results slot. For resistances mediated by a CNA event, as is the case
for UPN06, `model_name` should be set to `"CNA"`; for resistance
mediated by a driver mutation (see vignette 2), use `"Driver"` instead.
The `dormancy` argument should be set to `TRUE` when the patient has
received a chemotherapeutic agent known to induce tumour cell dormancy,
such as cytarabine. Additional arguments allow fine-grained control over
the MCMC sampler (number of chains, iterations per chain, warmup length,
and so on); see
[`?TOSCA::fit`](https://caravagnalab.github.io/TOSCA/reference/fit.md)
for full details.

### Should you trust the result?

Always check the convergence report before trusting a
[`fit()`](https://caravagnalab.github.io/TOSCA/reference/fit.md) result
— an inference that hasn’t converged shouldn’t be interpreted,
regardless of how plausible the numbers look. That said, TOSCA’s
classification of pre-existing versus de novo resistance has held up
well under scrutiny: validated on simulated tumour evolution with a
known ground truth, across both copy-number- and mutation-mediated
resistance, and under deliberate violations of the model’s own
assumptions (e.g. non-constant growth rates), it correctly classified
pre-existing versus de novo resistance in roughly 94–98% of simulated
cases. In the real haematological cases studied in the reference paper,
several TOSCA-inferred timings were independently corroborated by
mutational-signature evidence never shown to the model during fitting.

``` r

UPN06 <- TOSCA::fit(
  UPN06,
  model_name = "CNA",
  dormancy   = TRUE
)
```

Upon completion,
[`fit()`](https://caravagnalab.github.io/TOSCA/reference/fit.md) prints
a summary report containing:

- **Convergence diagnostics:** whether all $`\hat{R} < 1.01`$, the
  number of divergent transitions, and whether the E-BFMI fell below 0.3
  in any chain.
- **Preliminary posterior predictive check:** whether the observed
  mutation count for each group falls between the mode and the 90th
  percentile of the posterior predictive distribution.
- **Parameter summary:** posterior estimates for each inferred
  parameter, including the posterior predictives.

A summary of the inference results can be retrieved at any time with:

``` r

TOSCA::get_fit_summary(UPN06)
#> # A tibble: 12 × 7
#>    variable        median      mean              rhat ess_bulk q5          q95  
#>    <chr>           <chr>       <chr>            <dbl>    <dbl> <chr>       <chr>
#>  1 t_eca           2012-4-2    2012-3-30        1.00    13705. 2012-1-1    2012…
#>  2 t_mrca_primary  2012-4-2    2012-3-30        1.00    13707. 2012-1-2    2012…
#>  3 t_dormancy_end  2014-2-19   2014-2-21        1.00    13758. 2013-12-13  2014…
#>  4 omega           10.87735    10.91731864825   1.00    10849. 9.420023    12.5…
#>  5 mu_Ganciclovir  2.24998e-07 2.2621728875e-07 1.00    12486. 1.939508e-… 2.62…
#>  6 t_mrca          2014-8-10   2014-8-9         1.00    20665. 2014-7-5    2014…
#>  7 t_cna[1]        2014-7-27   2014-7-28        1.00    22244. 2014-6-27   2014…
#>  8 m_clock_primary 1           1.101375         1.00    32121. 0           4    
#>  9 m_clock         844         845.6413         1.00    39650. 757         939  
#> 10 m_gcv           1342        1343.491475      1.000   41340. 1218        1474 
#> 11 alpha           18          18.100675        1.00    39867. 11          26   
#> 12 beta            1           1.72385          1.00    30732. 0           5
```

The fitted object also exposes the raw posterior draws, model
specification, and diagnostic summary directly:

``` r

UPN06$Fit$posteriors
#> $stan_posterior
#> # A draws_df: 10000 iterations, 4 chains, and 35 variables
#>    lp__ t_eca t_mrca_primary t_dormancy_end t_mrca_tr t_cna_tr[1] omega
#> 1  -675    19             19             21        19          19  12.1
#> 2  -673    19             19             21        19          19  12.0
#> 3  -674    19             19             21        20          20  11.1
#> 4  -673    19             19             21        19          19   9.5
#> 5  -673    19             19             21        19          19   9.4
#> 6  -673    19             19             21        20          19   9.9
#> 7  -674    19             19             21        19          19  11.5
#> 8  -673    19             19             21        20          20  10.3
#> 9  -674    19             19             21        20          20  11.1
#> 10 -673    19             19             21        20          20  12.0
#>    mu_th_step[1]
#> 1        1.9e-07
#> 2        2.1e-07
#> 3        2.3e-07
#> 4        2.5e-07
#> 5        2.5e-07
#> 6        2.5e-07
#> 7        2.1e-07
#> 8        2.2e-07
#> 9        2.4e-07
#> 10       2.0e-07
#> # ... with 39990 more draws, and 27 more variables
#> # ... hidden reserved variables {'.chain', '.iteration', '.draw'}
#> 
#> $timing_posteriors
#> # A tibble: 40,000 × 5
#>    t_eca     t_mrca_primary t_dormancy_end t_mrca    `t_cna[1]`
#>    <chr>     <chr>          <chr>          <chr>     <chr>     
#>  1 2012-2-23 2012-2-24      2014-3-17      2014-7-21 2014-7-5  
#>  2 2012-2-26 2012-2-26      2014-4-9       2014-8-11 2014-7-28 
#>  3 2012-5-22 2012-5-22      2013-12-23     2014-7-23 2014-7-16 
#>  4 2012-2-19 2012-2-19      2014-2-21      2014-7-18 2014-6-30 
#>  5 2012-2-23 2012-2-23      2014-2-24      2014-7-16 2014-6-27 
#>  6 2012-3-15 2012-3-15      2014-2-21      2014-8-1  2014-7-9  
#>  7 2012-1-15 2012-1-15      2014-4-5       2014-6-28 2014-6-24 
#>  8 2012-3-23 2012-3-23      2014-1-22      2014-7-7  2014-6-25 
#>  9 2012-4-2  2012-4-3       2014-3-23      2014-9-10 2014-9-4  
#> 10 2012-6-3  2012-6-3       2014-1-9       2014-8-24 2014-8-9  
#> # ℹ 39,990 more rows
#> 
#> $posterior_predictive_checks
#> # A tibble: 40,000 × 5
#>    m_clock_primary m_clock m_gcv alpha  beta
#>              <dbl>   <dbl> <dbl> <dbl> <dbl>
#>  1               4     852  1270    21     2
#>  2               3     808  1298    12     0
#>  3               0     860  1294    24     1
#>  4               0     903  1223    13     2
#>  5               1     755  1156    13     3
#>  6               3     822  1415    17     2
#>  7               2     871  1297    21     1
#>  8               2     814  1286    19     3
#>  9               1     804  1276    13     1
#> 10               1     873  1380    17     7
#> # ℹ 39,990 more rows
#> 
#> $rates_posteriors
#> # A tibble: 40,000 × 2
#>    omega mu_Ganciclovir
#>    <dbl>          <dbl>
#>  1 12.1     0.000000193
#>  2 12.0     0.000000206
#>  3 11.1     0.000000227
#>  4  9.47    0.000000246
#>  5  9.43    0.000000245
#>  6  9.85    0.000000250
#>  7 11.5     0.000000210
#>  8 10.3     0.000000222
#>  9 11.1     0.000000239
#> 10 12.0     0.000000199
#> # ℹ 39,990 more rows
UPN06$Fit$model_info
#> $model_name
#> [1] "CNA"
#> 
#> $dormancy
#> [1] TRUE
UPN06$Fit$diagnostic_summary
#> $num_divergent
#> [1] 0 0 0 0
#> 
#> $num_max_treedepth
#> [1]  17   1   4 190
#> 
#> $ebfmi
#> [1] 0.9993433 1.0070580 0.9925853 0.9717988
```

## Watching it actually run

The examples above use pre-computed results, since a real fit on
WGS-scale data takes a while. To see the whole pipeline —
[`init()`](https://caravagnalab.github.io/TOSCA/reference/init.md) then
[`fit()`](https://caravagnalab.github.io/TOSCA/reference/fit.md) then a
plot — actually execute, here it is live on `exampleData_Driver`, the
toy driver-model dataset from the previous vignette. It’s small enough
to sample in a few seconds even with a real, not pre-computed, fit:

``` r

data("exampleData_Driver")

toy <- init(
  mutations   = exampleData_Driver$Input$Mutations,
  samples     = exampleData_Driver$Input$Samples,
  therapies   = exampleData_Driver$Input$Therapies,
  parameters  = exampleData_Driver$Input$Parameters,
  sample_name = "toy-driver"
)

toy <- fit(
  toy,
  model_name   = "Driver",
  n_chains     = 2,
  n_iterations = 800,
  warm_up      = 500
)
#> 
#> --- Start Sampling ---
#> 
#> --- End Sampling ---
#> 
#> --- Sampling Diagnostics ---
#> Convergence (Rhat < 1.01): ✅ Yes (max Rhat = 1.008)
#> Divergent transitions: 0 / 1600 (0.00%)
#> EBFMI < 0.3 in 0 / 2 chains
#> 
#> --- Posterior Predictive Checks ---
#>           name pass
#> 1 sbs1_primary TRUE
#> 2 sbs1_relapse TRUE
#> 3        sbs11 TRUE
#> 
#> --- Inference summary ---
#>          variable         median                mean     rhat  ess_bulk
#> 1           t_eca       2000-3-8           2000-2-28 1.002330  778.6061
#> 2  t_mrca_primary      2000-3-17            2000-3-9 1.006269  691.2371
#> 3       mu_driver 4.62863585e-08 4.8260910021875e-08 1.001284  796.0054
#> 4           omega      4.9445061      4.974460772625 1.003706  864.0282
#> 5          t_mrca     2000-11-25          2000-11-30 1.000567  708.0581
#> 6        t_driver      2000-5-27           2000-5-24 1.002252  535.9155
#> 7 m_clock_primary              0               0.745 1.001269 1586.7671
#> 8         m_clock             76             83.1875 1.002083 1210.8278
#> 9        m_driver            155           168.86875 1.000188 1166.0992
#>               q5             q95
#> 1      2000-1-10        2000-4-1
#> 2      2000-1-22        2000-4-2
#> 3 2.95827131e-08 7.303974405e-08
#> 4     4.53292796     5.538601255
#> 5      2000-8-13        2001-4-8
#> 6      2000-2-24       2000-8-13
#> 7              0               3
#> 8             34             161
#> 9             74          313.05
```

These are deliberately reduced settings, fine for a toy dataset this
small and fast to run here, but not representative of what a real
analysis should use — the earlier UPN06 example’s defaults (4 chains,
10000 iterations, 5000 warmup) are a more realistic starting point for
WGS-scale data. Even so, notice the convergence report above: this small
run already converges cleanly. A first look at the result, using the
plotting functions from the next vignette:

``` r

plot_timing(toy)
```

![](3-running-the-inference_files/figure-html/unnamed-chunk-7-1.png)
