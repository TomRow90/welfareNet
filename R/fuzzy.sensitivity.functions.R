#' Prior sensitivity analysis for network density differences
#'
#' This function takes p value matrices for two independent networks, and a numeric vector of different priors
#' to use in construction of fuzzy networks. Fuzzy networks for all the different priors are constructed
#' and P(delta > epsilon) is computed for each, where delta is the network density delta distribution, and
#' where epsilon is the difference of interest e.g. P(delta > 0).
#'
#' @param p.value.matrix1 p value matrix for network 1
#' @param p.value.matrix2 p value matrix for network 2
#' @param priors numeric vector containing the different priors to use for construction of the fuzzy networks
#' @param epsilon the effect of interest e.g. P(delta > epsilon)
#'
#' @return dataframe containing P(delta > epsilon) across the different priors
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
#' # perform prior sensitivity analysis
#' density.sens <- fuzzy.density.prior.sensitivity(p.value.matrix1 = ee.net$p.values,
#' p.value.matrix2 = std.net$p.values,
#' priors = seq(0.1,0.5,0.05),
#' epsilon = 0)
#'
#' print(density.sens)
#'
#'@export

fuzzy.density.prior.sensitivity <- function(p.value.matrix1, p.value.matrix2, priors, epsilon) {

  #check node names are colnames
  if(is.null(colnames(p.value.matrix1))) stop(paste("Please ensure p value matrices have dimnames as node names"))
  if(is.null(colnames(p.value.matrix2))) stop(paste("Please ensure p value matrices have dimnames as node names"))

  # to store results
  res <- as.data.frame(matrix(0, nrow = length(priors), ncol = 2))
  colnames(res) <- c("prior","P(delta > epsilon)")

  # loop through each prior
  for(i in 1:length(priors)) {

    fuzzy1 <- estimate.fuzzy.network(p.value.matrix1, prior = priors[i])
    fuzzy2 <- estimate.fuzzy.network(p.value.matrix2, prior = priors[i])

    dens1 <- fuzzy.density.distribution(fuzzy1$fuzzy.network)
    dens2 <- fuzzy.density.distribution(fuzzy2$fuzzy.network)

    delta <- fuzzy.difference.distribution(prob.x = dens1$density.pmf$probability,
                                           prob.y = dens2$density.pmf$probability)

    idx <- which(delta$delta == epsilon)
    p <- sum(delta$prob[(idx+1):nrow(delta)])

    res$prior[i] <- priors[i]
    res$`P(delta > epsilon)`[i] <- p

  }

  return(res)
}




#' Prior sensitivity analysis for network degree differences
#'
#' This function takes p value matrices for two independent networks, and a numeric vector of different priors
#' to use in construction of fuzzy networks. Fuzzy networks for all the different priors are constructed from which,
#' the delta distribution of node degree differences is constructed. P(delta > epsilon) is then
#' computed for each node for each different prior, where epsilon is the difference of interest e.g. P(delta > 0)
#'
#' @param p.value.matrix1 p value matrix for network 1
#' @param p.value.matrix2 p value matrix for network 2
#' @param priors numeric vector containing the different priors to use for construction of the fuzzy networks
#' @param epsilon the effect of interest e.g. P(delta > epsilon)
#'
#' @return sensitivity.list = list of length equal to length of prior vector supplied containing P(delta > epsilon)
#' for each node for each prior where each list entry corresponds to a different prior
#'
#' @references Raimondo and De Domenico (2021) Measuring topological descriptors of complex networks under uncertainty. Physical Review E. DOI: https://doi.org/10.1103/PhysRevE.103.022311
#'
#' @examples
#' #' # load data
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
#' degree.sens <- fuzzy.degree.prior.sensitivity(p.value.matrix1 = ee.net$p.values,
#' p.value.matrix2 = std.net$p.values,
#' priors = seq(0.1,0.5,0.05),
#' epsilon = 1)
#'
#' print(degree.sens)
#'
#' @export


fuzzy.degree.prior.sensitivity <- function(p.value.matrix1, p.value.matrix2, priors, epsilon) {

  #check node names are colnames
  if(is.null(colnames(p.value.matrix1))) stop(paste("Please ensure p value matrices have dimnames as node names"))
  if(is.null(colnames(p.value.matrix2))) stop(paste("Please ensure p value matrices have dimnames as node names"))

  # create empty list to store results for each node
  sensitivity.list <- list()

  node.number <- ncol(p.value.matrix1)

  # loop through priors
  for(i in 1:length(priors)) {

    res <- as.data.frame(matrix(0, nrow = node.number, ncol = 3))
    colnames(res) <- c("prior","node","P(delta > epsilon)")
    res$node <- colnames(p.value.matrix1)

    fuzzy1 <- estimate.fuzzy.network(p.value.matrix1, prior = priors[i])
    fuzzy2 <- estimate.fuzzy.network(p.value.matrix2, prior = priors[i])

    deg1 <- fuzzy.degree.distributions(network = fuzzy1$fuzzy.network)
    deg2 <- fuzzy.degree.distributions(network = fuzzy2$fuzzy.network)

    # loop through each node within each prior
    for(j in 1:node.number) {

        delta <- fuzzy.difference.distribution(prob.x = as.vector(as.numeric(deg1$degree.pmf[j,-1])),
                                            prob.y = as.vector(as.numeric(deg2$degree.pmf[j,-1])))

        idx <- which(delta$delta == epsilon)
        p <- sum(delta$prob[(idx+1):nrow(delta)])

        res$prior[j] <- priors[i]
        res$`P(delta > epsilon)`[j] <- p
    }

  sensitivity.list[[i]] <- res

  }

  return(sensitivity.list = sensitivity.list)
}





#' Prior sensitivity analysis for network density of fuzzy differential network
#'
#' This function takes the p value matrix for a differential network, and a numeric vector of different priors
#' to use in construction of a fuzzy differential network. Fuzzy differential networks for all the different priors
#' are constructed and expected values of network density and degree of each node is computed for each prior.
#'
#' @param p.value.matrix p value matrix for the fuzzy differential network
#' @param priors numeric vector containing the different priors to use for construction of the fuzzy networks
#'
#' @return sensitivity.list = list of length equal to length of prior vector supplied containing P(delta > epsilon)
#' for each node for each prior where each list entry corresponds to a different prior
#'
#'
#' @examples
#' #' # load data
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
#' # network comparison analysis
#' net.compare <- compare.zero.order.networks(data1 = ee.data,
#'                                            data2 = std.data,
#'                                            network1 = ee.net,
#'                                            network2 = std.net,
#'                                            permutations = 99,
#'                                            adjust = "none")
#'
#' # construct fuzzy differential network
#' fuzzy.differential <- estimate.fuzzy.network(p.value.matrix = net.compare$differential.p.values,
#'                                              prior = 0.25)
#'
#' # sensitivity analysis
#' differential.dens.sens <- fuzzy.differential.density.prior.sensitivity(p.value.matrix = net.compare$`P values`,
#' priors = seq(0.1,0.5,0.05))
#'
#' print(differential.dens.sens)
#'
#' @export


fuzzy.differential.density.prior.sensitivity <- function(p.value.matrix, priors) {

  # dimnames check
  if(is.null(colnames(p.value.matrix))) stop(paste("Please ensure p value matrix has dimnames as node names"))

  # to store results
  res <- as.data.frame(matrix(0, nrow = length(priors), ncol = 2))
  colnames(res) <- c("prior","mean")

  # loop through each prior
  for(i in 1:length(priors)) {

    fuzzy <- estimate.fuzzy.network(p.value.matrix, prior = priors[i])

    lower <- fuzzy$fuzzy.network[lower.tri(fuzzy$fuzzy.network)]

    exp.val <- sum(lower)

    res$prior[i] <- priors[i]
    res$mean[i] <- exp.val

  }

  return(res)
}




#' Prior sensitivity analysis for node degrees of fuzzy differential network
#'
#' This function takes the p value matrix for a differential network, and a numeric vector of different priors
#' to use in construction of a fuzzy differential network. A fuzzy differential network for all the different priors is constructed
#' and the expected value for the degree of each node is constructed for each prior.
#'
#' @param p.value.matrix p value matrix for the fuzzy differential network
#' @param priors numeric vector containing the different priors to use for construction of the fuzzy networks
#'
#' @return sensitivity.list = list of length equal to length of prior vector supplied containing expected values
#' for each node for each prior where each list entry corresponds to a different prior
#'
#'
#' @examples
#' #' # load data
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
#' # network comparison analysis
#' net.compare <- network.comparison.analysis(data1=ee.data,
#' data2=std.data,
#' network1=ee.net,
#' network2 = std.net,
#' permutations = 99,
#' adjust = "none")
#'
#' # construct fuzzy differential network
#' fuzzy.differential <- estimate.fuzzy.network(p.value.matrix = net.compare$differential.p.values,
#' priors = 0.25)
#'
#' # sensitivity analysis
#' differential.degree.sens <- fuzzy.differential.degree.prior.sensitivity(p.value.matrix = net.compare$differential.p.values,
#' priors = seq(0.1,0.5,0.05))
#'
#' print(differential.degree.sens)
#'
#' @export

fuzzy.differential.degree.prior.sensitivity <- function(p.value.matrix, priors) {

  # dimnames check
  if(is.null(colnames(p.value.matrix))) stop(paste("Please ensure p value matrix has dimnames as node names"))

  # to store results
  res <- as.data.frame(matrix(0, nrow = length(priors), ncol = ncol(p.value.matrix) + 1))
  colnames(res) <- c("prior",colnames(p.value.matrix))
  res$prior <- priors

  # loop through each prior
  for(i in 1:length(priors)) {

    fuzzy <- estimate.fuzzy.network(p.value.matrix, prior = priors[i])
    dimnames(fuzzy$fuzzy.network) <- dimnames(p.value.matrix)

    exp.vals <- rowSums(fuzzy$fuzzy.network)

    res[i,-1] <- as.numeric(as.vector(exp.vals))

  }

  return(res)
}
