#' Estimate a GGM network (pearson, spearman, or kendall)
#'
#' Estimate a full order partial correlation matrix (GGM) with hypothesis testing
#' using the \pkg{ppcor} R package.
#'
#' @param data data as data frame - must have column names
#' @param alpha alpha level for hypothesis tests default = 0.05
#' @param method Character: what type of correlation should be computed?
#'  Pearson, Spearman, or Kendall?
#' @param npn logical. should the non-paranormal transformation be applied prior to network estimation? Default = FALSE
#'
#' @return
#' \describe{
#'   \item{\code{structure}}{the undirected unweighted network structure}
#'    \item{\code{saturated.net}}{matrix of all partial correlation estimates}
#'    \item{\code{selected.net}}{thresholded weighted partial correlation matrix}
#'    \item{\code{p.values}}{matrix of P values for each edge weight}
#' }
#'
#' @references Kim S (2015) ppcor: Partial and Semi-Partial (Part) Correlation.
#' doi:10.32614/CRAN.package.ppcor. R package version 1.1.
#' https://CRAN.R-project.org/package=ppcor.
#'
#' @examples
#' # generate a true network
#' true.network <- bootnet::genGGM(10, p=0.25, nei=1, graph="smallworld")
#'
#' # simulate data
#' data <- sim.data(true.network, 100)
#'
#' # estimate network
#' net <- pcor.network(data, method="pearson", alpha=0.05, npn = FALSE)
#'
#' # visualise
#' qgraph::qgraph(net$structure, layout='circle')
#' qgraph::qgraph(net$selected.net)
#' qgraph::qgraph(net$saturated.net)
#'
#' @export


pcor.network <- function(data, method = "spearman", alpha, npn = FALSE) {

  # check dimension of data and stop if high dimensional
  if(ncol(data) >= nrow(data)) stop(paste("high dimensional data (more variables than samples): Cannot compute non-regularised partial correlation matrix"))

  # check missing data
  if(any(is.na(data))) stop(paste("Missing data present: function does not support missing data"))

  # colnames check
  if(is.null(colnames(data))) stop(paste("Please ensure data has columnn names"))


  # check for npn transform
  if(npn == TRUE) {

    data <- npn.transform(data)

  }

  # calculate node and edge sizes
  nodes <- ncol(data)
  edges <- nodes *(nodes - 1) / 2

  # estimate and P values using ppcor
  estimate <- ppcor::pcor(data, method=method)

  # assign estimates to saturated net
  saturated.net <- estimate$estimate

  # assign p values to matrix
  net.p <- estimate$p.value

  # select network based on alpha thresholding
  structure <- matrix(0, nrow=ncol(data), ncol=ncol(data))
  dimnames(structure) <- list(colnames(data), colnames(data))

  selected.ind <- which(net.p < alpha)
  structure[selected.ind] <- 1
  selected.net <- structure * saturated.net

  return(list(structure = structure,
              saturated.net = saturated.net,
              selected.net = selected.net,
              p.values = net.p))

}
