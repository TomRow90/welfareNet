#' Get expected values and variance for node degrees
#'
#'
#' @param network a fuzzy network as a matrix where edge weights are edge inclusion probabilities
#' @return a dataframe with expected values and variances for the degree of each node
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
#' # estimate dcor network
#' ee.net <- zero.order.network(data = ee.data,
#'                              method = "dcor",
#'                              select="sig",
#'                              threshold = 0.05,
#'                              adjust = "none")
#'
#' # create fuzzy network from net object
#' fuzzy.net <- estimate.fuzzy.network(p.value.matrix = ee.net$p.values, prior = 0.5)
#'
#' # get summaries of degree distributions
#' degree.summary <- fuzzy.summarise.degree(fuzzy.net = fuzzy.net$fuzzy.network)
#'
#' print(degree.summary)
#'
#'
#'@export


fuzzy.summarise.degree <- function(fuzzy.net) {

  # check 0 on diagonals
  if(any(diag(fuzzy.net) != 0) == TRUE ) stop(paste("Diagonal contains non-zeros.
                                                    Check that the supplied matrix are
                                                    probabilities of edge inclusion"))


  # check node names are colnames
  if(is.null(colnames(fuzzy.net))) stop(paste("Please ensure fuzzy network has dimnames as node names"))

  # calculate expected value
  mu <- apply(fuzzy.net, 1, function(x) sum(x))

  # calculate variance
  v <- apply(fuzzy.net, 1, function(x) sum(x*(1-x)))

  # create dataframe return
  res <- data.frame(node = colnames(fuzzy.net),
                    expected.value = mu,
                    variance = v,
                    row.names = NULL)

  #returns
  return(res)

}
