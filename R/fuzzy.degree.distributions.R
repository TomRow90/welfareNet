#' Estimate degree distributions from a fuzzy network
#'
#' This function applies the approach in Raimondo and De Domenico (2021) and takes a fuzzy network
#' where the edge weights are probabilities of edge inclusion (e.g. fuzzy.network from
#' estimate.fuzzy.network), and returns the probability mass function and the cumulative probability
#' distribution for the degree of each node using the \pkg{poibin} R package.
#'
#' @param network matrix of edge inclusion probabilities.
#'
#' @return
#' \describe{
#'   \item{\code{degree.pmf}}{matrix contain PMF for each nodes degree}
#'   \item{\code{degree.cdf}}{matrix containing CDF for each nodes degree}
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
#'
#' # estimate dcor network so we can get the unadjusted P values
#' net <- zero.order.network(data=ee.data,
#'                           method = "dcor",
#'                           select="sig",
#'                           threshold = 0.05,
#'                           adjust = "none")
#'
#' # create fuzzy network from net object
#' fuzzy.net <- estimate.fuzzy.network(net$p.values, prior=0.5)
#'
#' # get degree probability distributions
#' degree.dist <- fuzzy.degree.distributions(network = fuzzy.net$fuzzy.network)
#'
#' # plot pmf of first node
#' degree.seq <- seq(0,(ncol(ee.data) -1),1)
#' plot(degree.seq, degree.dist$degree.pmf[6,-1])
#' lines(degree.seq, degree.dist$degree.pmf[6,-1])
#'
#'@export


fuzzy.degree.distributions <- function(network) {

  #check 0 on diagonals
  if(any(diag(network) != 0) == TRUE ) stop(paste("Diagonal contains non-zeros.
                                                    Check that the supplied matrix are
                                                    probabilities of edge inclusion"))

  if(is.null(dimnames(network)) == TRUE ) stop(paste("Error: please add dimnames to network"))

  # create dataframes to store distributions
  degree.pmf <- as.data.frame(matrix(0, ncol=ncol(network)+1, nrow=ncol(network)))
  colnames(degree.pmf) <- c("node",as.character(seq(0,ncol(network)-1,1)))
  degree.pmf$node <- colnames(network)

  degree.cdf <- as.data.frame(matrix(0, ncol=ncol(network)+1, nrow=ncol(network)))
  colnames(degree.cdf) <- c("node",as.character(seq(0,ncol(network)-1,1)))
  degree.cdf$node <- colnames(network)

  # fill in probabilities for pmf
  for(i in 1:nrow(degree.pmf)) {

    degree.pmf[i,2:(ncol(network)+1)] <- poibin::dpoibin(kk=seq(0,(ncol(network)-1),1), pp=network[i,-i])

  }


  # fill in probabilities for cdf
  for(i in 1:nrow(degree.cdf)) {

    degree.cdf[i,2:(ncol(network)+1)] <- poibin::ppoibin(kk=seq(0,(ncol(network)-1),1), pp=network[i,-i])

  }

  return(list(degree.pmf = degree.pmf,
              degree.cdf = degree.cdf))

}





