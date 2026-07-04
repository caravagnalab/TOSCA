# Plot clinical timeline + posterior times with MAP

Plot clinical timeline + posterior times with MAP

## Usage

``` r
plot_timing_MAP(x)
```

## Arguments

- x:

  TOSCA obj

## Value

posterior distributions of the inferred timing variables on the clinical
timeline (alternative visualisation)

## Examples

``` r
data("exampleFit")
plot_timing_MAP(exampleFit)
#> Warning: Dropping 'draws_df' class as required metadata was removed.
#> No id variables; using all as measure variables
#> Joining with `by = join_by(variable)`
#> Scale for y is already present.
#> Adding another scale for y, which will replace the existing scale.
#> Warning: No shared levels found between `names(values)` of the manual scale and the
#> data's colour values.
```
