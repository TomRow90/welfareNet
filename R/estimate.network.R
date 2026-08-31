#' Wrapper function to estimate conditional dependence networks (PMRFs) from a variety of packages
#'
#' This function is a wrapper around bootnet, mgm, BDgraph, BGGM, BMGM, and welfareNet and is used
#' in the R shiny simulation app. It is recommended to use the relevant packages directly for
#' an empirical network model. It is implemented here mostly as an aid to running the simulations
#' required in the welfareNet simulator app.
#'
#' @param data data as data frame - must have column names
#' @param estimator character. See details for list of available options
#' @param ... arguments specific to each package and model
#'
#' @return the unweighted undirected adjacency matrix
#'
#' @details
#' Available arguments for estimator include:
#' "zero_order_network" = distance, pearson, spearman, or kendall correlation network
#'
#' "cdit_01" = 01-graph algorithm using distance correlation and first order conditional distance correlation
#'
#' "non_reg_GGM" = GGM using pearson, spearman or kendall
#'
#' "reg_GGM" = regularised GGM with pearson or spearman correlation matrix via bootnet R package
#'
#' "reg_MGM" = MGM with the OR edge selection rule via mgm R package
#'
#' "BGGM_GGM"= GGM estimated with BGGM R package
#'
#' "BGGM_GCGM" = GCGM estimated with BGGM R package
#'
#' "BDgraph_GGM" = GGM estimated with BDgraph R package
#'
#' "BDgraph_GCGM" = GCGM estimated with BDgraph R package
#'
#' "BMGM" = MGM with via BMGM R package
#'
#'
#' @export


estimate.network <- function(data, estimator, ...) {


  estimator.map <- list(

    # frequentist options available
    zero_order_network = function(data, npn = FALSE, ...) {

      if(npn == TRUE) {

        data <- npn.transform(data)

      }

      net <- welfareNet::zero.order.network(data=data, ...)
      return(net$structure)
    },

    cdit_01 = function(data, ...) {

      net <- welfareNet::cdit.01.network(data=data, ...)
      return(net$structure)

    },

    non_reg_GGM = function(data, ...) {

      net <- welfareNet::pcor.network(data = data, ...)
      return(net$structure)

    },

    reg_MGM = function(data, npn = FALSE, type = NULL, ...) {

      if(npn == TRUE) {

        idx <- which(type == "g")
        data[, idx] <- npn.transform(data[, idx])

      }

      data <- as.matrix(data)

      net <- mgm::mgm(
        data = data,
        lambdaSel = "EBIC",
        type = type,
        ...
      )

      return(sign(abs(net$pairwise$wadj)))
    },

    reg_GGM = function(data, ...) {

      net <- bootnet::estimateNetwork(data = data, default = "EBICglasso", verbose = FALSE, ...)
      return(sign(abs(net$graph)))

    },


    # Bayesian options available
    BGGM_GGM = function(data, bf.threshold, ...) {

      data <- as.matrix(data)

      est <- BGGM::explore(Y = data, type = "continuous", progress = FALSE, ...)
      net <- BGGM::select(object = est, BF_cut = bf.threshold, alternative = "two.sided")
      return(net$Adj_10)

    },

    BGGM_GCGM = function(data, bf.threshold, ...) {

      data <- as.matrix(data)

      est <- BGGM::explore(Y = data, type = "mixed", progress = FALSE, ...)
      net <- BGGM::select(object = est, BF_cut = bf.threshold, alternative = "two.sided")
      return(net$Adj_10)

    },


    BDgraph_GGM = function(data, prob.threshold, ...) {

      est <- BDgraph::bdgraph(data = data, method = "ggm", algorithm = "bdmcmc", verbose = FALSE, ...)
      net <- BDgraph::select(bdgraph.obj = est, cut = prob.threshold, vis = FALSE)
      net[lower.tri(net)] <- t(net)[lower.tri(net)]

      return(net)

    },

    BDgraph_GCGM = function(data, prob.threshold, ...) {

      est <- BDgraph::bdgraph(data = data, method = "gcgm", algorithm = "bdmcmc", verbose = FALSE, threshold = 1e-8, ...)
      net <- BDgraph::select(bdgraph.obj = est, cut = prob.threshold, vis = FALSE)
      net[lower.tri(net)] <- t(net)[lower.tri(net)]

      return(net)

    },

    BMGM = function(data, prob.threshold, ...) {

      est <- BMGM::bmgm(X = data, bfdr = 0.10, verbose = FALSE, cont = FALSE, ...)
      probs <- est$inclusion_probs
      net <- matrix(0, ncol = ncol(data), nrow = ncol(data))
      idx <- which(probs > prob.threshold)
      net[idx] <- 1

      return(net)

    }

  )

  if (!estimator %in% names(estimator.map)) {
    stop(paste("Unknown estimator:", estimator))
  }

  do.call(estimator.map[[estimator]], c(list(data = data), list(...)))

}
