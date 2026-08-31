#' Estimate P(delta < 0), P(delta = 0) and P(delta > 0) given a delta distribution
#'
#' Within the fuzzy network analysis framework, this function accepts a discrete delta distribution
#' object from the fuzzy.difference.distribution function, and computes P(delta < 0), P(delta = 0) and
#' P(delta > 0), which, given the two independent networks used to construct the delta distribution
#' corresponds to P(X1 < X2), P(X1 = X2) and P(X1 > X2). For example, if the delta distribution supplied
#' is the delta distribution for a given nodes degree, then this function will compute the P(degree_net1 < degree_net2),
#' P(degree_net1 = degree_net2) and P(degree_net1 > degree_net2).
#'
#' @param delta fuzzy.difference.distribution object
#'
#' @return
#' \describe{
#'   \item{\code{P_greater}}{P(descriptor_net1 > descriptor_net2)}
#'   \item{\code{P_less}}{P(descriptor_net1 < descriptor_net2)}
#'   \item{\code{P_equal}}{P(descriptor_net1 = descriptor_net2)}
#' }
#'
#'
#' @examples
#' # load data
#' data(enrichment.data)
#'
#' #create dataset for group of fish housed with environmental enrichment
#' ee.data <- enrichment.data[enrichment.data$condition == 2, -1]
#' std.data <- enrichment.data[enrichment.data$condition == 1, -1]
#'
#' # estimate dcor network
#' ee.net <- zero.order.network(data = ee.data,
#'                              method = "dcor",
#'                              select="sig",
#'                              threshold = 0.05,
#'                              adjust = "none")
#'
#' std.net <- zero.order.network(data = std.data,
#'                              method = "dcor",
#'                              select="sig",
#'                              threshold = 0.05,
#'                              adjust = "none")
#'
#' # create fuzzy network from net object
#' ee.fuzzy <- estimate.fuzzy.network(ee.net$p.values, prior=0.5)
#' std.fuzzy <- estimate.fuzzy.network(std.net$p.values, prior = 0.5)
#'
#' # get degree probability distributions
#' ee.density <- fuzzy.density.distribution(network = ee.fuzzy$fuzzy.network)
#' std.density <- fuzzy.density.distribution(network = std.fuzzy$fuzzy.network)
#'
#' # get the delta distributions
#' density.delta <- fuzzy.difference.distribution(prob.x = ee.density$density.pmf$probability,
#'                                                prob.y = std.density$density.pmf$probability)
#'
#' # compute probabilities
#' density.difference.probs <- fuzzy.delta.probabilities(delta = density.delta)
#' density.difference.probs
#'
#'@export

fuzzy.delta.probabilities <- function(delta) {

  idx <- which(delta$delta == 0)

  P_greater <- sum(delta$prob[(idx + 1):nrow(delta)])
  P_less    <- sum(delta$prob[1:(idx - 1)])
  P_equal   <- delta$prob[idx]

  return(list(P_greater = P_greater,
              P_less = P_less,
              P_equal = P_equal))

}
