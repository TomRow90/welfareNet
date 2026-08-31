#' Example Dataset
#'
#' A data set containing behavioural variables from an enrichment experiment.
#' Column 1 is the housing condition intervention (1 = unenriched, 2 = enriched)
#' and columns 2 to 9 are different behavioural variables.
#'
#' @format A data frame with 40 rows and 10 variables:
#' \describe{
#'   \item{housing condition}{numeric: binary variable representing housing condition assignment, 0 = unenriched, 1 = enriched}
#'   \item{diving bottom}{numeric: proportion of time in bottom zone of novel tank diving test}
#'   \item{opercular beat rate}{numeric: opercular beat rate at 1 minute into novel tank diving test}
#'   \item{social density}{numeric: mean binary social network density in a social network assay}
#'   \item{activity}{numeric: Proportion of video intervals in which at least 1 fish from the tank crossed a zonal line}
#'   \item{aggression}{numeric: Proportion of video intervals in which at least 1 fish from the tank displayed aggressive behaviour}
#'   \item{foraging}{numeric: Proportion of video intervals in which at least 1 fish from the tank performed a foraging behaviour}
#'   \item{wall swimming}{numeric: Proportion of video intervals in which at least 1 fish from the tank performed wall swimming}
#'   \item{vertical distribution}{numeric: Mean proportion of fish in the top zone of the home tank}

#' }
#' @source Real experimental data
"enrichment.data"
