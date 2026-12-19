# Sequential detection of emerging variants

Applies a sequential probability ratio test (SPRT) or a CUSUM procedure
to each lineage, to decide at which time point the data are sufficient
to call the lineage "emerging" rather than stable. The SPRT is built on
the binomial sampling distribution of the counts, so the amount of
sequencing enters the decision; its error rates are approximate (see
Details).

## Usage

``` r
alert_threshold(
  data,
  method = c("sprt", "cusum"),
  alpha = 0.05,
  beta = 0.1,
  delta_0 = 0,
  delta_1 = 0.03,
  threshold = 5
)
```

## Arguments

- data:

  An `lfq_data` object.

- method:

  Detection method: `"sprt"` (default) for the sequential probability
  ratio test, or `"cusum"` for the cumulative sum control chart.

- alpha:

  Nominal false alarm probability of the SPRT: the probability of
  stopping for `delta_1` when the growth rate is `delta_0`. Default
  0.05. Not used by the CUSUM, apart from the `confidence` column.

- beta:

  Nominal probability that the SPRT stops for `delta_0` when the growth
  rate is `delta_1`. Default 0.10. Not used by the CUSUM.

- delta_0:

  Growth rate under the null hypothesis, as the change per week (7 days)
  in the logit of the lineage frequency. Default 0 (frequency is
  stable).

- delta_1:

  Growth rate under the alternative hypothesis, in the same unit.
  Default 0.03, a multiplication of the odds \\p / (1 - p)\\ by
  \\e^{0.03} \approx 1.03\\ per week. Must differ from `delta_0` for the
  SPRT.

- threshold:

  CUSUM decision threshold. Default 5.0. Only used when
  `method = "cusum"`.

## Value

A tibble with one row per lineage and columns

- lineage:

  Lineage name.

- date:

  For the SPRT, the date at which the test stopped, that is the first
  time point at which a boundary was crossed, or the last date if no
  boundary was reached. For the CUSUM, the date of the alert, or the
  last date.

- statistic:

  Log-likelihood ratio at that date (SPRT) or CUSUM value.

- alert:

  `TRUE` if the SPRT stopped for `delta_1`, or the CUSUM reached
  `threshold`.

- direction:

  For the SPRT: `"emerging"` if the test stopped for `delta_1`
  (`"declining"` when `delta_1 < delta_0`), `"stable"` if it stopped for
  `delta_0`, and `"inconclusive"` if no boundary was reached. For the
  CUSUM: `"emerging"` or `"stable"`.

- confidence:

  `1 - alpha`, a nominal value.

## Details

**SPRT.** For each lineage, the count \\x_t\\ out of \\n_t\\ sequences
at time \\t\\ (in weeks from the first date) is taken as binomial with
\$\$\mathrm{logit}(p_t) = a + \delta t .\$\$ The test is of \\H_0:
\delta = \delta_0\\ against \\H_1: \delta = \delta_1\\, with the
intercept \\a\\ as a nuisance parameter. After each time point \\s \ge
2\\ the statistic is the difference of the two profile log-likelihoods
of the first \\s\\ time points, \$\$\Lambda_s = \max_a \ell_s(a,
\delta_1) - \max_a \ell_s(a, \delta_0) .\$\$ The test stops for \\H_1\\
at the first \\s\\ with \\\Lambda_s \ge \log((1-\beta)/\alpha)\\ and for
\\H_0\\ at the first \\s\\ with \\\Lambda_s \le
\log(\beta/(1-\alpha))\\. Later time points are not used, so a lineage
that starts to grow after the test has stopped for \\H_0\\ is not
flagged. As long as the lineage has no sequences at all, or all of them,
\\\Lambda_s = 0\\.

Counts and totals from several locations on the same date are added, so
the test is on the pooled series. A lineage without a row for a date, or
for one location on a date, is taken to have a count of zero there, and
the total of that date and location still enters \\n_t\\. This is how
[`fit_model`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md)
reads a missing row. Every lineage is therefore tested on all dates of
the data, from the first one.

This is the test of Wald (1945) with the nuisance parameter replaced by
its maximum-likelihood value under each hypothesis, the large-sample
approach to composite hypotheses of Cox (1963). Wald's boundaries give
error probabilities of about `alpha` and `beta` for two simple
hypotheses. With an estimated intercept this holds only approximately
and in large samples: `alpha` and `beta` are nominal values, not
guaranteed bounds. Three further limits apply. The counts are assumed
binomial; overdispersed counts give more false alarms than `alpha`. One
test is run per lineage, with no adjustment for the number of lineages.
The series can end before a boundary is reached (`"inconclusive"`), so
the probability of an alert within the observed dates can be below
`1 - beta` for a lineage growing at `delta_1`.

**Unit of `delta`.** \\\delta\\ is the change per week in the logit of
the frequency of the lineage among all sequences. The growth rates of
[`fit_model`](https://cuiweig.github.io/lineagefreq/reference/fit_model.md)
are also per week (`time_scale` is 7 days), but they are slopes of
\\\log(p_v / p\_{\mathrm{pivot}})\\, relative to the pivot lineage. With
two lineages the two definitions agree for the non-pivot lineage. With
more than two, the logit slope of lineage \\v\\ is its growth rate minus
the frequency-weighted mean of the growth rates of the other lineages,
which changes over time; the linear logit trend is then an
approximation.

**CUSUM** accumulates changes in the logit of the observed frequency:
\\S_t = \max(0, S\_{t-1} + (x_t - k))\\ where \\x_t\\ is the change in
logit frequency between consecutive time points (frequencies clipped to
\\\[0.001, 0.999\]\\) and \\k\\ is the allowance `delta_1 / 2`. An alert
is raised when \\S_t\\ reaches `threshold`. Sample sizes do not enter,
and no error rate is attached to a given `threshold`.

## References

Wald A (1945). Sequential tests of statistical hypotheses. *Annals of
Mathematical Statistics*, 16(2), 117–186.

Cox DR (1963). Large sample sequential tests for composite hypotheses.
*Sankhya: The Indian Journal of Statistics, Series A*, 25(1), 5–12.

## See also

[`summarize_emerging`](https://cuiweig.github.io/lineagefreq/reference/summarize_emerging.md)
for non-sequential trend tests,
[`detection_horizon`](https://cuiweig.github.io/lineagefreq/reference/detection_horizon.md)
for prospective power analysis.

## Examples

``` r
# \donttest{
sim <- simulate_dynamics(n_lineages = 3,
  advantages = c("A" = 1.5, "B" = 0.8),
  n_timepoints = 15, seed = 1)
alerts <- alert_threshold(sim)
alerts
#> # A tibble: 3 × 6
#>   lineage date       statistic alert direction confidence
#>   <chr>   <date>         <dbl> <lgl> <chr>          <dbl>
#> 1 A       2027-01-02      3.37 TRUE  emerging        0.95
#> 2 B       2027-01-02     -2.45 FALSE stable          0.95
#> 3 ref     2027-01-09     -3.42 FALSE stable          0.95
# }
```
