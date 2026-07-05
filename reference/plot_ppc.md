# Plot posterior predictive checks

Plot posterior predictive checks

## Usage

``` r
plot_ppc(x)
```

## Arguments

- x:

  TOSCA object

## Value

plot of the posterior predictive distribution versus the real value of
all mutation groups provided in input

## Examples

``` r
data("exampleFit")
plot_ppc(exampleFit)
#> Warning: Dropping 'draws_df' class as required metadata was removed.
#> Warning: Dropping 'draws_df' class as required metadata was removed.
#> Warning: Dropping 'draws_df' class as required metadata was removed.
#> Warning: Dropping 'draws_df' class as required metadata was removed.
#> Warning: Dropping 'draws_df' class as required metadata was removed.
#> Warning: Dropping 'draws_df' class as required metadata was removed.
#> Warning: Dropping 'draws_df' class as required metadata was removed.
```
