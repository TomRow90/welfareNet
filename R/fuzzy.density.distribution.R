#' Estimate network density probability distribution from a fuzzy network
#'
#' This function takes a fuzzy network where the edge weights are probabilities of edge inclusion
#' (e.g. fuzzy.network object from estimate.fuzzy.network), and returns the probability mass function
#' and the cumulative probability distribution for the network density according to the method
#' reported in Raimondo and De Domenico (2021) using the \pkg{poibin} R package.
#'
#' @param network matrix of edge inclusion probabilities.
#'
#' @return
#' \describe{
#'   \item{\code{density.pmf}}{data frame containing density PMF}
#'   \item{\code{density.cdf}}{data frame containing density CDF}
#' }
#'
#' @references Raimondo and De Domenico (2021) Measuring topological descriptors of complex networks under uncertainty. Physical Review E. DOI: https://doi.org/10.1103/PhysRevE.103.022311
#' @references Hong Y and R Core Team (2024) poibin: The Poisson Binomial Distribution. R package version 1.6. CRAN. DOI: https://doi.org/10.32614/CRAN.package.poibin

#' @examples
#' # load data
#' data(enrichment.data)
#'
#' # create dataset for group of fish housed with environmental enrichment
#' ee.data <- enrichment.data[enrichment.data$condition == 2, -1]
#'
#' # estimate dcor network
#' ee.net <- zero.order.network(data = ee.data,
#'                              method = "dcor",
#'                              select="sig",
#'                              threshold = 0.05,
#'                              adjust = "none")
#'
#' # create fuzzy network from net object
#' fuzzy.net <- estimate.fuzzy.network(ee.net$p.values, prior=0.5)
#'
#' # get density probability distributions
#' density.dist <- fuzzy.density.distribution(network = fuzzy.net$fuzzy.network)
#'
#' # plot pmf of first node
#' plot(density.dist$density.pmf$density, density.dist$density.pmf$probability)
#' lines(density.dist$density.pmf$density, density.dist$density.pmf$probability)
#'
#'@export


fuzzy.density.distribution <- function(network) {

  # checks
  if(!is.matrix(network)) stop(paste("Error: network should be a matrix object"))
  if(any(network > 1 | network < 0)) stop(paste("Error: fuzzy network edges are probabilities and should be within 0 to 1"))


  nodes <- ncol(network)
  edges <- nodes * (nodes - 1) / 2
  K <- 0:edges

  # PMF
  density.pmf <- poibin::dpoibin(kk = K,
                                 pp = network[upper.tri(network)])

  pmf.data <- data.frame(density = K,
                         probability = density.pmf)


  # CDF
  density.cdf <- poibin::ppoibin(kk = K,
                                 pp = network[upper.tri(network)])

  cdf.data <- data.frame(density = K,
                         probability = density.cdf)


  return(list(density.pmf = pmf.data,
              density.cdf = cdf.data))

}
