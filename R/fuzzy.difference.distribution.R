#' Estimate a distribution of the difference in density or degree for fuzzy networks
#'
#' As part of the fuzzy functions based on Raimondo and De Domenico (2021) this function
#' takes two probability distributions which represent distributions for either network
#' density or a single node degree from two independent networks and constructs a probability
#' distribution of the difference.
#'
#' @param prob.x probability distribution for descriptor from network 1
#' @param prob.y probability distribution for descriptor from network 2
#'
#' @return
#' \describe{
#'   \item{\code{delta.distribution}}{data frame containing the probability distribution}
#' }
#'
#' @references Raimondo and De Domenico (2021) Measuring topological descriptors of complex networks under uncertainty. Physical Review E. DOI: https://doi.org/10.1103/PhysRevE.103.022311
#'
#' @examples
#' # load data
#' data(enrichment.data)
#'
#' # create dataset for group of fish housed with environmental enrichment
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
#' ee.fuzzy <- estimate.fuzzy.network(p.value.matrix = ee.net$p.values,
#'                                    prior=0.5)
#' std.fuzzy <- estimate.fuzzy.network(p.value.matric = std.net$p.values,
#'                                     prior = 0.5)
#'
#' # get degree probability distributions
#' ee.degree <- fuzzy.degree.distributions(network = ee.fuzzy$fuzzy.network)
#' std.degree <- fuzzy.degree.distributions(network = std.fuzzy$fuzzy.network)
#'
#' # get probability distribution of the degree difference
#' delta.distribution <- fuzzy.difference.distribution(prob.x = as.numeric(ee.degree$degree.pmf[1,-1]),
#'                                                     prob.y = as.numeric(std.degree$degree.pmf[1,-1]))
#' delta.distribution
#'
#' # plot
#' plot(delta.distribution$delta, delta.distribution$prob)
#' lines(delta.distribution$delta, delta.distribution$prob)
#'
#'
#'@export


fuzzy.difference.distribution <- function(prob.x, prob.y) {

  # this gives the values the descriptors can take for each distribution
  descriptor.vals.x <- 0:(length(prob.x)-1)
  descriptor.vals.y <- 0:(length(prob.y)-1)

  # this gives all possible combinations of the descriptors
  grid <- expand.grid(x=descriptor.vals.x, y=descriptor.vals.y)

  # if x and y are independent, probability of each combination
  # is computed by multiplying the probabilities that each are a given value
  # i.e. the joint probability distribution
  grid$prob <- prob.x[grid$x+1] * prob.y[grid$y+1]

  # compute the density difference of each possible combination
  grid$delta <- grid$x-grid$y

  # sum the probabilities that are equal differences based on law of total probability
  delta.distribution <- as.data.frame(aggregate(prob ~ delta, data=grid, sum))

  return(delta.distribution)

}
