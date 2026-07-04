# Produce collective plot of prior vs posterior for all inferred parameters

Produce collective plot of prior vs posterior for all inferred
parameters

## Usage

``` r
plot_prior_vs_posterior(x)
```

## Arguments

- x:

  TOSCA obj

## Value

plot of prior versus posterior distribution for all rate parameters

## Examples

``` r
data("exampleFit")
plot_prior_vs_posterior(exampleFit)
#> Warning: Dropping 'draws_df' class as required metadata was removed.
#> Warning: Dropping 'draws_df' class as required metadata was removed.
#> Warning: Dropping 'draws_df' class as required metadata was removed.
#> Warning: The dot-dot notation (`..density..`) was deprecated in ggplot2 3.4.0.
#> ℹ Please use `after_stat(density)` instead.
#> ℹ The deprecated feature was likely used in the TOSCA package.
#>   Please report the issue at <https://github.com/caravagnalab/TOSCA/issues>.
```
