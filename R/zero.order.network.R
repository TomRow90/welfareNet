#' Estimate a zero order dependency network
#'
#' This function takes data and estimates a zero order dependency network. The dependency
#' measure used can be one of "dcor" (distance correlation), "pearson", "spearman", or "kendall".
#' It returns the saturated network (used if compare.zero.order.networks is performed)
#' as well as the 'selected' weighted network where weights lower than the user specified
#' statistical threshold are set to 0. It also returns the structure of the selected network
#' (the unweighted adjacency/network). Missing data is handled using pairwise complete
#' observations. For distance correlation network it relies on the \pkg{energy} R package,
#' and for the other correlations it uses base R stats.
#'
#' @param data data as dataframe - must have column names
#' @param method character: type of dependence measure to use. Current options are "dcor", "pearson", "spearman", or "kendall"
#' @param select method for present/absent edge selection. Can either be "saturated"
#'  for no thresholding or "sig" for significance testing (default)
#' @param dcor.permutations if \code{select = "sig"} and \code{method = "dcor"}, how many permutations should
#'  be performed for the dcor permutation test for each edge weight (default = 1000).
#' @param threshold if \code{select = "sig"}, threshold on the P values or adjusted P values
#' for which edges will be included if P < threshold
#' @param adjust if \code{select = "sig"}, which method should be used for P value adjustment?
#' Can be any method from base R \pkg{stats} \code{p.adjust} function
#' @param npn logical: should data be transformed using the non-paranormal from the R package \pkg{huge}
#'
#' @return
#' \describe{
#'   \item{\code{saturated.net}}{the saturated dcor network}
#'   \item{\code{selected.net}}{the thresholded network if \code{select = "sig"},
#'    or saturated network if \code{select = "saturated"}}
#'   \item{\code{p.vals}}{p value or p_adj value matrix if thresholding is selected}
#'   \item{\code{structure}}{undirected unweighted network structure}
#'   \item{\code{edge.set}}{edge list with estimates and P values}
#'   \item{\code{dcor.perms}}{replicates used for dcor permutation test}
#'   \item{\code{threshold}}{value used for edge thresholding if
#'    \code{select = "sig"}}
#'   \item{\code{select}}{character specifying edge selection method chosen}
#'   \item{\code{method}}{character specifying type of dependence}
#'  }
#'
#'  @references Rizzo M, Szekely G (2024) energy: E-Statistics: Multivariate Inference via the
#'  Energy of Data. doi:10.32614/CRAN.package.energy R package version 1.7-12,
#'  <https://CRAN.R-project.org/package=energy>.
#'
#' @examples
#'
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
#'                              threshold = 0.1,
#'                              adjust = "BY")
#'
#' std.net <- zero.order.network(data = std.data,
#'                              method = "dcor",
#'                              select="sig",
#'                              threshold = 0.1,
#'                              adjust = "BY")
#'
#' # visualise
#' par(mfrow=c(1,2))
#' node.names <- colnames(ee.data)
#' qgraph::qgraph(net1$selected.net,
#'                theme = 'colorblind',
#'                layout='circle',
#'                label.scale=FALSE,
#'                label.cex=0.5,
#'                labels=node.names,
#'                vsize=5,
#'                maximum=1)
#'
#' qgraph::qgraph(std.net$selected.net,
#'                theme = 'colorblind',
#'                layout='circle',
#'                label.scale=FALSE,
#'                label.cex=0.5,
#'                labels=node.names,
#'                vsize=5,
#'                maximum=1)
#'
#'
#' @export


zero.order.network <- function(data, method = "dcor", select="sig", dcor.permutations=NULL, threshold=0.05, adjust = "none", npn = FALSE) {

  # check
  if(!method %in% c("dcor","pearson","spearman","kendall")) stop(paste("Error: method must be one of: dcor, pearson, spearman, or kendall"))

  # colnames check
  if(is.null(colnames(data))) stop(paste("Please ensure data has columnn names"))

  # calculate node and edge sizes
  nodes <- ncol(data)
  edges <- nodes *(nodes - 1) / 2

  # create matrices/dataframes to store results in
  saturated.net <- matrix(0, nrow=ncol(data), ncol=ncol(data))
  dimnames(saturated.net) <- list(colnames(data), colnames(data))

  selected.net <- matrix(0, nrow=ncol(data), ncol=ncol(data))
  dimnames(selected.net) <- list(colnames(data), colnames(data))

  net.p <- matrix(0, nrow=ncol(data), ncol=ncol(data))
  dimnames(net.p) <- list(colnames(data), colnames(data))

  # edge list - saves calculating each edge weight twice in symmetric matrix form
  edge.set <- as.data.frame(matrix(0, nrow = edges, ncol = 4))
  colnames(edge.set) <- c("edge", "value","P value", adjust)
  pairs <- combn(colnames(data), 2, FUN = function(x) paste(x, collapse = "-"), simplify = FALSE)
  pairs <- as.character(pairs)
  edge.set$edge <- pairs
  edge.set[,4] <- NA

  # check for npn transform
  if(npn == TRUE) {

    data <- npn.transform(data)

  }

  # estimate dependence for each edge in edge list
  for (i in 1:nrow(edge.set)) {

    #get first node pair
    node.pair <- strsplit(edge.set[i,1], "-")
    v1 <- node.pair[[1]][1]
    v2 <- node.pair[[1]][2]

    v1.ind <- which(colnames(data) == v1)
    v2.ind <- which(colnames(data) == v2)

    x <- data[,v1.ind]
    y <- data[,v2.ind]

    d <- na.omit(cbind(x,y))
    colnames(d) <- c("x","y")

    x <- d[,1]
    y <- d[,2]

    # dcor network
    if(method == "dcor") {

      if(select == "sig") {

        if(is.null(dcor.permutations)) dcor.permutations <- 1000

        dc <- energy::dcor.test(x,y, R = dcor.permutations)

        edge.set$value[i] <- dc$statistic
        edge.set$`P value`[i] <- dc$p.value

      } else {

       dc <- energy::dcor(x,y)

        edge.set$value[i] <- dc
        edge.set$`P value`[i] <- NA

      }
    }

      # pearson, spearman or kendall correlation network
      if(method %in% c("pearson","spearman","kendall")) {

        obj <- cor.test(x,y, method = method, use = "pairwise.complete.obs")

        edge.set$value[i] <- obj$estimate
        edge.set$`P value`[i] <- obj$p.value

      }

  }

  # fill in saturated dcor network matrix
  saturated.net[lower.tri(saturated.net)] <- edge.set$value
  saturated.net[upper.tri(saturated.net)] <- t(saturated.net)[upper.tri(saturated.net)]
  dimnames(saturated.net) <- list(colnames(data), colnames(data))

  # fill in adjust column according to adjust argument
  edge.set[,3] <- edge.set$`P value`
  edge.set[,4] <- p.adjust(edge.set$`P value`, method=adjust)

  # select edges according to thresholding criteria
  if(select == "sig") {

    # matrix to store P values
    net.p <- matrix(0, nrow=nodes, ncol=nodes)
    dimnames(net.p) <- list(colnames(data),colnames(data))

    # fill in
    net.p[lower.tri(net.p)] <- edge.set[,4]
    net.p[upper.tri(net.p)] <- t(net.p)[upper.tri(net.p)]

    # select edges based on threshold
    non.sig.ind <- which(net.p >= threshold)
    selected.net <- saturated.net
    selected.net[non.sig.ind] <- 0

  } else if(select == "saturated") {

    selected.net <- saturated.net
  }


  return(list(saturated.net = saturated.net,
              selected.net = selected.net,
              p.values = net.p,
              structure = abs(sign(selected.net)),
              edge.set = edge.set,
              threshold = threshold,
              select = select,
              method = method))

}
