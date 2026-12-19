# Check if 'CmdStan' backend is available

Returns `TRUE` if 'CmdStanR' and 'CmdStan' are installed. Bayesian
engines require this. The check gives no warning when they cannot be
found.

## Usage

``` r
lfq_stan_available()
```

## Value

Logical scalar.

## Examples

``` r
lfq_stan_available()
#> [1] FALSE
```
