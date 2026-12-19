# Decompose variant fitness into transmissibility and immune escape

Partitions the observed growth advantage of each lineage into two
components: intrinsic transmissibility (fitness in a fully naive
population) and immune escape (additional fitness gained from evading
population immunity). This decomposition follows the framework of
Figgins and Bedford (2025), where the effective fitness of lineage \\v\\
is modeled as \\f_v(t) = \beta_v \cdot (1 - \pi_v(t))\\ with \\\beta_v\\
representing intrinsic transmissibility and \\\pi_v(t)\\ the proportion
of the population with neutralizing immunity against \\v\\.

## Usage

``` r
fitness_decomposition(fit, landscape, generation_time)
```

## Arguments

- fit:

  An `lfq_fit` object from
  [`fit_model`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md).

- landscape:

  An `immune_landscape` object from
  [`immune_landscape`](https://cuiweig.github.io/lineagefreq/reference/immune_landscape.md).

- generation_time:

  Mean generation time in days. It links the growth rates of the fit to
  reproduction numbers (see Details).

## Value

A `fitness_decomposition` object (S3 class) with components:

- decomposition:

  Tibble with one row per lineage and the columns below. The three
  components are growth rates relative to the pivot of the fit, per
  `time_scale` days of the fit (7 for the built-in engines), and satisfy
  `observed_advantage = beta + escape_contribution`.

  `lineage`

  :   Lineage name.

  `observed_advantage`

  :   Fitted growth rate \\\delta_v\\; 0 for the pivot.

  `beta`

  :   Intrinsic transmissibility component, \\(s / g) \log(\beta_v /
      \beta\_{\text{ref}})\\, obtained as the remainder.

  `escape_contribution`

  :   Immune escape component, positive for a lineage that meets less
      immunity than the pivot.

  `transmissibility_fraction`, `escape_fraction`

  :   Absolute values of `beta` and of `escape_contribution`, each
      divided by the sum of the two absolute values. They add up to 1,
      and are shares of the advantage only when the two components have
      the same sign. When both components are zero the two fractions are
      0.5. `NA` for the pivot.

- fit:

  The input lfq_fit object.

- landscape:

  The input immune_landscape.

- generation_time:

  Generation time used.

## Details

The effective fitness \\f_v(t)\\ is read as the effective reproduction
number of lineage \\v\\, \\R_v(t) = \beta_v S_v(t)\\ with susceptible
fraction \\S_v(t) = 1 - \pi_v(t)\\, so that relative to the pivot
lineage of the fit \$\$\log\frac{R_v(t)}{R\_{\text{ref}}(t)} =
\log\frac{\beta_v}{\beta\_{\text{ref}}} +
\log\frac{S_v(t)}{S\_{\text{ref}}(t)}.\$\$ The package relates the
growth rate \\\delta_v\\ of a fit to the relative reproduction number by
\\R_v / R\_{\text{ref}} = \exp(\delta_v \\ g / s)\\, where \\g\\ is the
generation time and \\s\\ the `time_scale` of the fit, both in days (see
[`growth_advantage`](https://cuiweig.github.io/lineagefreq/reference/growth_advantage.md)).
Multiplying the identity by \\s / g\\ and averaging over the fitted
period gives the decomposition on the scale of the fitted growth rate:
\$\$\delta_v = \frac{s}{g} \log\frac{\beta_v}{\beta\_{\text{ref}}} +
\text{escape}\_v, \qquad \text{escape}\_v = \frac{s}{g} \\
\overline{\log\frac{S_v}{S\_{\text{ref}}}}.\$\$ The escape component is
computed from the landscape, the bar denoting the mean over its dates
within the fitted period, and the intrinsic component `beta` is
\\\delta_v - \text{escape}\_v\\. A lineage that meets less immunity than
the pivot (\\S_v \> S\_{\text{ref}}\\) has a positive escape component.
To express a component as a ratio of reproduction numbers, use
`exp(component * generation_time / time_scale)`; the two ratios multiply
to the relative reproduction number of
[`growth_advantage`](https://cuiweig.github.io/lineagefreq/reference/growth_advantage.md).

The fit has one growth rate per lineage for the whole period. If
immunity is constant over the period the decomposition is exact under
the model. If immunity changes, \\\delta_v\\ is an average of a growth
rate that changes over time, and `beta` equals \\(s / g) \log(\beta_v /
\beta\_{\text{ref}})\\ only to the extent that this average weights the
dates equally.

Only immunity estimates dated within the fitted period are used. Several
estimates for the same lineage and date are averaged. Susceptible
fractions below 0.01 are set to 0.01. A lineage of the fit without an
estimate in the period gets `NA` components, with a warning; the call
fails if this is the pivot.

When the landscape holds a cross-immunity matrix \\C\\, the immunity
against lineage \\j\\ on a date is taken as \\\min(1, \sum_i \pi_i
C\_{ij})\\, the sum running over the lineages of the landscape. A date
enters this calculation only if every lineage with a non-zero weight
\\C\_{ij}\\ has an estimate on it.

## References

Figgins MD, Bedford T (2025). Jointly modeling variant frequencies and
case counts to estimate relative variant severity. *medRxiv*.
[doi:10.1101/2024.12.02.24318334](https://doi.org/10.1101/2024.12.02.24318334)

## See also

[`immune_landscape`](https://cuiweig.github.io/lineagefreq/reference/immune_landscape.md)
for constructing the immunity input,
[`selective_pressure`](https://cuiweig.github.io/lineagefreq/reference/selective_pressure.md)
for population-level summaries of the growth rates.

## Examples

``` r
# \donttest{
sim <- simulate_dynamics(n_lineages = 3,
  advantages = c("A" = 1.3, "B" = 0.9),
  n_timepoints = 15, seed = 1)
fit <- fit_model(sim, engine = "mlr")

imm_data <- data.frame(
  date = rep(unique(sim$.date), each = 3),
  lineage = rep(c("A", "B", "ref"), length(unique(sim$.date))),
  immunity = c(rep(c(0.2, 0.5, 0.4),
    length(unique(sim$.date))))
)
il <- immune_landscape(imm_data, date, lineage, immunity)
fd <- fitness_decomposition(fit, il, generation_time = 5)
fd
#> 
#> ── Fitness decomposition 
#> Pivot: ref | Generation time: 5 days
#> Components are growth rates per 7 days, relative to the pivot
#> 
#> A: 26% intrinsic / 74% escape (delta = 0.2579)
#> B: 37% intrinsic / 63% escape (delta = -0.1061)
# }
```
