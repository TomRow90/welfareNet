#' Estimate a 0-1 network using conditional distance independence tests
#'
#' This algorithm estimates a 0-1 graph using distance correlation from the \pkg{energy} R package
#' and conditional distance correlation from the \pkg{cdcsis} R package. For each edge,
#' P values are computed for all zero-order (distance correlation) and first order (conditional
#' distance correlation) tests, and an edge is retained if the maximum P value is < threshold.
#'
#'
#' @param data data as data frame - must have column names
#' @param alpha the alpha level for the maximum P value
#' @param dcor.permutations number of permutations for dcor test (default = 1000)
#' @param num.boots number of bootstraps to calculate P value (default = 1000) of the cdit
#' @param cores how many computer cores should be used when performing cdcor significance test
#' @param progress.bar logical. Should a progress bar be displayed in the console? defaults to TRUE
#'
#' @return
#' \describe{
#'   \item{\code{structure}}{the undirected unweighted network structure}
#'   \item{\code{alpha}}{the alpha level used for the significance tests}
#' }
#'
#' @references Hu W, Huang M, Pan W, Wang X, Wen C, Tian Y, Zhang H, Zhu J (2024) cdcsis:
#' Conditional Distance Correlation Based Feature Screening and Conditional
#' Independence Inference. doi:10.32614/CRAN.package.cdcsis. R package version 2.0.5,
#' https://CRAN.R-project.org/package=cdcsis.
#' @references Rizzo M, Szekely G (2024) energy: E-Statistics: Multivariate Inference via the
#' Energy of Data. doi:10.32614/CRAN.package.energy R package version 1.7-12,
#' <https://CRAN.R-project.org/package=energy>.
#'
#' @examples
#' # load data
#' data(enrichment.data)
#'
#' # estimate q1-cdit network using maximum P value
#' # num.boots low here, increase for real
#' net <- cdit.01.network(data=enrichment.data[,-c(4,5)], alpha=0.1,
#'                        num.boots=99, cores=10, progress.bar = TRUE)
#'
#' # visualise network
#' shapes <- c("square", rep("circle",6))
#' colour <- c("lightblue", rep("white",6))
#' qgraph::qgraph(net$structure,
#'               layout='circle',
#'               labels=colnames(enrichment.data)[-c(4,5)],
#'               label.scale=FALSE,
#'               label.cex=0.5,
#'               shape = shapes,
#'               color = colour,
#'               vsize=5,
#'               label.font=c(rep(1,9),4),
#'               maximum=1)
#'
#'
#' @export


cdit.01.network <- function(data, alpha=0.1, dcor.permutations = 1000, num.boots = 1000, cores=1, progress.bar = TRUE) {

  # column name check
  if(is.null(colnames(data))) stop(paste("Please ensure data has column names"))

  #n ode and edge size
  nodes <- ncol(data)
  edges <- nodes * (nodes - 1) / 2

  # node names
  node.names <- colnames(data)

  # conditioning sets
  test.number <- choose(nodes-1, 1)
  conditioning.sets <- as.data.frame(t(combn(node.names, 1)))

  # edge pairs
  pairs <- unlist(pairs <- combn(colnames(data), 2, FUN = function(x) paste(x, collapse = "-"), simplify = FALSE))

  # edge list
  edge.set <- as.data.frame(matrix(0, nrow = edges, ncol = 2))
  colnames(edge.set) <- c("edge", "adj")
  edge.set$edge <- pairs


  # data frame to store results of all q order tests
  results <- as.data.frame(matrix(0, nrow = length(pairs) * test.number, ncol=4))
  colnames(results) <- c("pair","test number","dcor","p value")
  results$pair <- rep(pairs, each = test.number)
  results$`test number` <- rep(1:test.number, length(pairs))

  # Initialise progress bar if TRUE
  if(progress.bar == TRUE) {

    pb <- txtProgressBar(min = 0, max = (nodes * (nodes - 1)) / 2, style = 3)
    progress <- 0  # Counter for progress tracking

  }

  # loop through each node pair
  for (i in 1:nrow(edge.set)) {

    v <- unlist(strsplit(edge.set$edge[i], "-"))
    v1 <- v[1]
    v2 <- v[2]

    p.vals <- vector()
    dcors <- vector()

    q.sets <- as.data.frame(conditioning.sets[!apply(conditioning.sets, 1, function(row) any(row %in% c(v1,v2))), ])

    # marginal
    d <- data[c(v1,v2)]
    d <- na.omit(d)
    x <- d[,v1]
    y <- d[,v2]
    dcor.test <- energy::dcor.test(x = x, y = y, R = 1000)
    p.vals <- append(p.vals, dcor.test$p.value)
    dcors <- append(dcors, dcor.test$estimates[2])

    # loop through all first order tests
    for (j in 1:(test.number-1)) {

      names <- as.character(q.sets[j,])

      # create dataset for first order tests and remove missing data rows at this stage
      d <- data[,c(v1,v2,names)]
      d <- na.omit(d)

      x <- d[,1]
      y <- d[,2]
      z <- d[,names]

      # conduct conditional distance independence test
      cdc.test1 <- cdcsis::cdcov.test(x,y,z, num.bootstrap=num.boots, num.threads = cores)
      cdc.test2 <- cdcsis::cdcov.test(y,x,z, num.bootstrap=num.boots, num.threads = cores)
      cdc.p.value <- mean(cdc.test1$p.value, cdc.test2$p.value)

      # add to p value vector
      p.vals <- append(p.vals, cdc.p.value)

      cdcor <- cdcsis::cdcor(x, y, z)
      dcors <- append(dcors, cdcor$statistic)

    }

    ind <- which(results$pair == edge.set$edge[i])

    results$`p value`[ind] <- p.vals
    results$dcor[ind] <- dcors

    # update progress bar if TRUE
    if(progress.bar == TRUE) {

      progress <- progress + 1
      setTxtProgressBar(pb, progress)

    }

  }


  # create adjacency matrices to fill in
  adj <- matrix(0,nrow=ncol(data), ncol=ncol(data))
  dimnames(adj) <- list(colnames(data), colnames(data))


  for(i in 1:nrow(edge.set)) {

    ind <- which(results$pair == edge.set$edge[i])

    res <- results[ind,]

    ifelse(max(res$`p value`) >= alpha, edge.set$adj[i] <- 0, edge.set$adj[i] <- 1)

  }


  adj[lower.tri(adj)] <- edge.set$adj
  adj[upper.tri(adj)] <- t(adj)[upper.tri(adj)]

  if(progress.bar == TRUE) close(pb)


  return(list(structure = adj,
              alpha = alpha,
              num.boots = num.boots))

}

