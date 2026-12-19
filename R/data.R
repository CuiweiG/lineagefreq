#' Simulated SARS-CoV-2 variant frequency data (US, 2022)
#'
#' A simulated dataset of weekly SARS-CoV-2 variant sequence counts
#' for the United States in 2022. Includes the BA.1 to BA.2 to
#' BA.4/5 to BQ.1 transition dynamics. This is simulated data (not
#' real GISAID data) to avoid license restrictions while preserving
#' realistic statistical properties.
#'
#' @format A data frame with 200 rows and 4 columns:
#' \describe{
#'   \item{date}{Collection date (Date, weekly).}
#'   \item{variant}{Variant name (character): BA.1, BA.2, BA.4/5,
#'     BQ.1, Other.}
#'   \item{count}{Number of sequences assigned to this variant
#'     in this week (integer).}
#'   \item{total}{Total sequences for this week (integer).}
#' }
#'
#' @source Simulated based on parameters from published CDC MMWR
#'   genomic surveillance reports and 'Nextstrain' public data.
#'
#' @examples
#' data(sarscov2_us_2022)
#' x <- lfq_data(sarscov2_us_2022, lineage = variant,
#'               date = date, count = count, total = total)
#' x
"sarscov2_us_2022"


#' Simulated influenza A/H3N2 clade frequency data
#'
#' A simulated dataset of weekly influenza A/H3N2 clade sequence
#' counts over a single Northern Hemisphere season (24 weeks).
#'
#' @format A data frame with 96 rows and 4 columns:
#' \describe{
#'   \item{date}{Collection date (Date, weekly).}
#'   \item{clade}{Clade name (character).}
#'   \item{count}{Number of sequences (integer).}
#'   \item{total}{Total sequences for this week (integer).}
#' }
#'
#' @source Simulated based on 'Nextstrain' influenza clade dynamics.
#'
#' @examples
#' data(influenza_h3n2)
#' x <- lfq_data(influenza_h3n2, lineage = clade,
#'               date = date, count = count, total = total)
#' x
"influenza_h3n2"


#' CDC SARS-CoV-2 variant proportions: JN.1 emergence (US, 2023-2024)
#'
#' Variant proportions from the CDC's national genomic surveillance
#' program covering the emergence and dominance of the SARS-CoV-2 JN.1
#' lineage in the United States, October 2023 through June 2024, with
#' sequence counts reconstructed from the proportions.
#'
#' The source table holds weighted proportion estimates, not sequence
#' counts. The national weighted estimates were summed within the
#' lineage groups listed below, over all rows of the source table for
#' a date, and divided by their total for that date; these shares are
#' the `proportion` column. `count` is the share times a nominal total
#' of 8,000, rounded, with the largest count of each date adjusted so
#' that the counts of the date add up to exactly 8,000.
#'
#' Every date therefore has 8,000 sequences. This number was chosen
#' for the reconstruction and is not the number of sequences behind
#' the estimates. Standard errors and intervals of a model fitted to
#' `count` follow from it, and say nothing about the precision of the
#' CDC estimates.
#'
#' @format A data frame with 171 rows and 4 columns: 9 lineage groups
#'   on 19 dates, 14 days apart, from 2023-10-14 to 2024-06-22.
#' \describe{
#'   \item{date}{End of the two-week period (Date; Saturdays).}
#'   \item{lineage}{Lineage group (character): JN.1, XBB.1.5, HV.1,
#'     HK.3, BA.2.86, KP.2, KP.3, JN.1.11.1, Other. `Other` holds
#'     every lineage of the source table outside the eight named
#'     groups.}
#'   \item{count}{Reconstructed sequence count (integer); the counts
#'     of a date add up to 8,000.}
#'   \item{proportion}{Share of the lineage group on the date
#'     (numeric, rounded to six decimals); the shares of a date add
#'     up to 1.}
#' }
#'
#' @source
#' CDC COVID Data Tracker, SARS-CoV-2 Variant Proportions.
#' Dataset ID: jr58-6ysp.
#' \url{https://data.cdc.gov/Laboratory-Surveillance/SARS-CoV-2-Variant-Proportions/jr58-6ysp}
#'
#' Public domain (U.S. Government Work, 17 USC 105).
#'
#' @references
#' Ma KC, et al. (2024). Genomic Surveillance for SARS-CoV-2 Variants:
#' Circulation of Omicron XBB and JN.1 Lineages - United States, May
#' 2023-September 2024. \emph{MMWR}, 73(42):938--945.
#' \doi{10.15585/mmwr.mm7342a1}
#'
#' @examples
#' data(cdc_sarscov2_jn1)
#' vd <- lfq_data(cdc_sarscov2_jn1,
#'                date = date, lineage = lineage, count = count)
#' fit <- fit_model(vd, engine = "mlr")
#' growth_advantage(fit, type = "relative_Rt", generation_time = 5)
"cdc_sarscov2_jn1"


#' CDC SARS-CoV-2 variant proportions: BA.1 to BA.2 transition (US, 2022)
#'
#' Variant proportions from the CDC's national genomic surveillance
#' program covering the Omicron BA.1 to BA.2 variant replacement in
#' the United States, December 2021 through June 2022, with sequence
#' counts reconstructed from the proportions. This is one of the
#' best-documented variant replacement events and serves as an
#' independent validation dataset.
#'
#' The data are weekly. They were built in the same way as
#' [cdc_sarscov2_jn1]: the national weighted estimates were summed
#' within the lineage groups listed below, over all rows of the source
#' table for a date, and divided by their total for that date, which
#' gives the `proportion` column. `count` is the share times a nominal
#' total of 8,000, rounded, with the largest count of each date
#' adjusted so that the counts of the date add up to exactly 8,000.
#'
#' Every date therefore has 8,000 sequences. This number was chosen
#' for the reconstruction and is not the number of sequences behind
#' the estimates. Standard errors and intervals of a model fitted to
#' `count` follow from it, and say nothing about the precision of the
#' CDC estimates.
#'
#' @format A data frame with 150 rows and 4 columns: 5 lineage groups
#'   on 30 dates, 7 days apart, from 2021-12-04 to 2022-06-25.
#' \describe{
#'   \item{date}{Week ending date (Date; Saturdays).}
#'   \item{lineage}{Lineage group (character): BA.1 (the source
#'     categories B.1.1.529, BA.1 and BA.1.1), BA.2, BA.2.12.1, BA.4/5
#'     (BA.4 and BA.5), Other (every other lineage of the source
#'     table).}
#'   \item{count}{Reconstructed sequence count per week (integer);
#'     the counts of a date add up to 8,000.}
#'   \item{proportion}{Share of the lineage group on the date
#'     (numeric, rounded to six decimals); the shares of a date add
#'     up to 1.}
#' }
#'
#' @source
#' CDC COVID Data Tracker, SARS-CoV-2 Variant Proportions.
#' Dataset ID: jr58-6ysp.
#' \url{https://data.cdc.gov/Laboratory-Surveillance/SARS-CoV-2-Variant-Proportions/jr58-6ysp}
#'
#' Public domain (U.S. Government Work, 17 USC 105).
#'
#' @references
#' Lyngse FP, et al. (2022). Household transmission of SARS-CoV-2
#' Omicron variant of concern subvariants BA.1 and BA.2 in Denmark.
#' \emph{Nature Communications}, 13:5760.
#' \doi{10.1038/s41467-022-33498-0}
#'
#' @examples
#' data(cdc_ba2_transition)
#' vd <- lfq_data(cdc_ba2_transition,
#'                date = date, lineage = lineage, count = count)
#' fit <- fit_model(vd, engine = "mlr", pivot = "BA.1")
#' # Relative Rt against BA.1, with an assumed generation time of 3.2 days
#' growth_advantage(fit, type = "relative_Rt", generation_time = 3.2)
"cdc_ba2_transition"
