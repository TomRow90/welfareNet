#' Estimate a fuzzy zero order dependence network
#'
#' This function takes a matrix of P values, alongside a matrix of prior probabilities of edge presence (or a single prior value
#' which is used as the prior probability for all edge), and applies the methods reported in Raimondo and De Domenico (2021) to
#' construct a 'fuzzy'network where edge weights are upper bounds on the posterior probabilities of edge presence. Recalibration of
#' P values to posterior probabilities is performed with the use of \pkg{pcal} R package,
#'
#' @param p.value.matrix a matrix containing pairwise P values for the edges. Diagonal should be 0.
#' @param prior A single value for the prior probability of edge inclusion or an n x n matrix where the
#' off diagonals represent prior probabilities of edge presence. A default of 0.5 is assumed for all edges
#' if not specified.
#'
#' @return
#' \describe{
#'   \item{\code{fuzzy.network}}{matrix where elements represent posterior
#'      probabilities of edge presence}
#'   \item{\code{p.values}}{matrix of the supplied p values}
#'   \item{\code{priors}}{matrix of the supplied priors}
#' }
#'
#' @references Raimondo and De Domenico (2021) Measuring topological descriptors of complex networks under uncertainty. Physical Review E. DOI: https://doi.org/10.1103/PhysRevE.103.022311
#'
#' @examples
#'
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
#' fuzzy.net <- estimate.fuzzy.network(p.value.matrix = net$p.values, prior = 0.5)
#'
#' # visualise
#' qgraph::qgraph(fuzzy.net$fuzzy.network,
#'                theme = 'colorblind',
#'                layout='circle',
#'                edge.labels=TRUE,
#'                labels=colnames(ee.data),
#'                label.scale=FALSE,
#'                label.cex=0.5,
#'                maximum=1,
#'                colFactor = 2)
#'
#'@export


estimate.fuzzy.network <- function(p.value.matrix, prior) {

  # check 0 on diagonals
  if(any(diag(p.value.matrix) != 0) == TRUE ) stop(paste("Diagonal contains non-zeros.
                                                          Check that the supplied matrix has 0
                                                          in the diagonals"))

  # check node names are colnames
  if(is.null(dimnames(p.value.matrix))) stop(paste("Please ensure p value matrix has dimnames as node names"))


  # number of nodes and edges in network
  nodes <- ncol(p.value.matrix)
  edges <- nodes * (nodes - 1) / 2

  # construct priors.matrix and associated checks
  if (is.null(prior)) {

    priors.matrix <- matrix(0.5, nrow = nodes, ncol = nodes)
    diag(priors.matrix) <- 0

  } else if (length(prior) == 1) {

    # single prior value
    priors.matrix <- matrix(prior, nrow = nodes, ncol = nodes)
    diag(priors.matrix) <- 0

  } else if (is.matrix(prior)) {

    # if full matrix supplied check correct dimensions
    if (!all(dim(prior) == c(nodes, nodes))) {
      stop("If 'prior' is a matrix it must be ncol(p.value.matrix) x ncol(p.value.matrix)")
    }

    priors.matrix <- prior
    diag(priors.matrix) <- 0

  } else {

    stop("Unsupported 'prior' format. Provide a single numeric, or an n x n matrix")

    }

  dimnames(priors.matrix) <- list(colnames(p.value.matrix), colnames(p.value.matrix))

  # -------------------------------------------

  # extract p value matrix
  p.vals <- p.value.matrix[lower.tri(p.value.matrix)]
  priors <- priors.matrix[lower.tri(priors.matrix)]
  posteriors <- rep(NA, edges)

  # note that in pcal below, the prior refers to the prior probability of the null hypothesis
  # the priors specified above refer to prior of edge presence (alternative hypothesis), so we need to subtract the prior from 1
  # before supplying these to pcalc
  priors <- 1 - priors

  # create fuzzy matrix to fill in
  fuzzy <- matrix(NA,nrow=nodes,ncol=nodes)
  diag(fuzzy) <- 0
  dimnames(fuzzy) <- list(colnames(p.value.matrix), colnames(p.value.matrix))

  # transform P values to posterior probabilities given the priors
  for(i in 1:length(p.vals)) {

    posteriors[i] <- 1 - pcal::pcal(p.vals[i], prior_prob = priors[i])

  }

  # fill in fuzzy network
  fuzzy[lower.tri(fuzzy)] <- posteriors
  fuzzy[upper.tri(fuzzy)] <- t(fuzzy)[upper.tri(fuzzy)]

  return(list(fuzzy.network = fuzzy,
              p.values = p.value.matrix,
              priors = priors.matrix))

}
