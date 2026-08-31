#' Perform network comparison analysis of zero-order networks with a permutation test
#'
#' This function performs network comparison analysis with a permutation test similar
#' to that developed for PMRF models by Van Borkulo et al (2023) but focuses on using
#' saturated weighted networks and appropriate network descriptors. It computes P values
#' for various global, nodal, and edge level differences between two saturated weighted
#' networks. It uses \pkg{welfareNet} zero-order correlation network objects from
#' zero.order.network function, automatically detecting which dependence measure was used.
#'
#' @param data1 the dataset as matrix or data frame for group 1
#' @param data2 the dataset as matrix or data frame for group 2
#' @param network1 the zero.order.network object of group 1
#' @param network2 the zero.order.network object of group 2
#' @param permutations the number of permutations to perform. Default is 1000
#' @param adjust character. Any method from \pkg{stats} p.adjust.methods for correction on the set of edge weight difference P values
#'
#' @return
#' \describe{
#'   \item{\code{dissimilarity.results}}{frobenius norm dissimiliarity, P and S value}
#'   \item{\code{global.results}}{global network topology estimates, difference, P and S values}
#'   \item{\code{strength.results}}{Node strength estimates, difference, P and S values}
#'   \item{\code{edge.differences}}{Edge weights, difference, P and S values}
#'   \item{\code{perms}}{list of all permuted null distributions for each network statistic}
#'   \item{\code{differential.p.values}}{p value matrix for the tests of edge weight differences}
#' }
#'
#' @details
#' At present, the following network descriptors are implemented. Frobenius norm expressed as a dissimiliarity,
#' weighted density, weighted clustering coefficient, node strength, and edge weight differences.
#'
#' Permutation P values are calculated as P = (b + 1) / (m + 1) where b is the number
#' of permutations where the test statistics is equal to or larger than the observed
#' value and m is the number of permutations.
#'
#' Note that in the returned objects/results, both the P and S value are supplied (and FDR if requested). For dissimilarity
#' the P value is one-sided, for all other network descriptors it is two-sided. The S value is also known as
#' the surprisal value and is simply calculated as -log2(P value). It converts the P value into binary 'bits' of
#' information against the test hypothesis and can be interpreted in the context of flipping a coin. That is, a
#' P value of 0.05 as an S value is 4.32, rounded to the nearest integer we can say that assuming the null hypothesis
#' (and all other assumptions) are true, then the result is as surprising as getting 4 heads in a row in a series
#' of coin tosses. See Rafi and Greenland (2020) for more information and explanation about the surprisal value.
#' Note however that if the number of permutation replicates is small then there is a limit on the size of the calculated
#' P value. In this case, one could try increasing the number of permutations to obtain a
#' more precise P value.
#'
#' @references van Borkulo et al (2023) Comparing network structures on three aspects: A permutation test.
#' Psychological Methods, 28(6), 1273–1285. https://doi.org/10.1037/met0000476
#' @references Rafi and Greenland (2020) Semantic and cognitive tools to aid statistical science: replace
#' confidence and significance by compatibility and surprise. BMC Med Res Methodol 20, 244 (2020).
#' https://doi.org/10.1186/s12874-020-01105-9
#'
#' @examples
#' # example code
#' data(enrichment.data)
#'
#' #create datasets for each groups
#' data1 <- enrichment.data[enrichment.data$condition == 1, -1]
#' data2 <- enrichment.data[enrichment.data$condition == 2, -1]
#'
#' #estimate dcor networks for each group
#' net1 <- zero.order.network(data1, select="saturated", method = "dcor")
#' net2 <- zero.order.network(data2, select="saturated", method = "dcor")
#'
#' #perform network comparison analysis permutation test
#' #permutation replicates set low here for speed (increase for real test)
#' test <- compare.zero.order.networks(data1=data1,
#'                                     data2=data2,
#'                                     network1=net1,
#'                                     network2=net2,
#'                                     permutations=99,
#'                                     adjust = "none")
#'
#' test$dissimilarity.results
#' test$global.results
#' test$strength.results
#' test$edge.differences
#'
#' @export


compare.zero.order.networks <- function(data1, data2, network1, network2, permutations, adjust = "none") {

  # check both networks are the same type of dependency
  if(network1$method != network2$method) stop(paste("networks must be of the same type of dependence measure"))

  # get dependency method
  method <- network1$method

  # get node and edge number
  nodes <- ncol(data1)
  edges <- nodes * (nodes - 1) / 2

  # get empirical networks
  net1 <- network1$saturated.net
  net2 <- network2$saturated.net

  # calculate empirical topological descriptors
  emperical.frob.norm <- frob.norm.dis(net1, net2, nodes)

  emperical.weighted.density.diff <- weighted.density(net1) - weighted.density(net2)

  emperical.weighted.cc.diff <- global.weighted.cc(net1) - global.weighted.cc(net2)

  emperical.strength.diff <- strength(net1) - strength(net2)

  emperical.edge.diff <- net1 - net2
  emperical.edge.diff <- emperical.edge.diff[lower.tri(emperical.edge.diff)]


  # permutation test function. Adapted from Van Borkulo et al (2023): https://psycnet.apa.org/record/2022-52276-001
  perm.test <- function(data1, data2) {

    nodes <- ncol(data1)
    edges <- nodes*(nodes - 1) / 2

    combined.data <- rbind(data1,data2)

    n.obs1 <- nrow(data1)
    n.obs2 <- nrow(data2)

    # generate permuted dataset
    s <- sample(1:(n.obs1 + n.obs2),n.obs1,replace=FALSE)
    x1perm <- combined.data[s,]
    x2perm <- combined.data[-s, ]

    # estimate networks
    perm.net1 <- zero.order.network(x1perm, select = "saturated", method = method)
    perm.net1 <- perm.net1$saturated.net

    perm.net2 <- zero.order.network(x2perm, select="saturated", method = method)
    perm.net2 <- perm.net2$saturated.net

    #global descriptors of permuted networks
    perm.frob.norm <- frob.norm.dis(perm.net1, perm.net2, nodes)

    perm.weighted.density.diff <- weighted.density(perm.net1) - weighted.density(perm.net2)

    perm.weighted.cc.diff <- global.weighted.cc(perm.net1) - global.weighted.cc(perm.net2)

    #centrality differences of permuted networks
    strength.diff <- strength(perm.net1) - strength(perm.net2)

    #edge differences of permuted networks
    edge.diff <- perm.net1 - perm.net2
    edge.diff <- edge.diff[lower.tri(edge.diff)]


    return(list(frob.norm = perm.frob.norm,
                weighted.density.diff = perm.weighted.density.diff,
                weighted.cc.diff = perm.weighted.cc.diff,
                strength.diff = strength.diff,
                edge.diff = edge.diff))
  }


  # run permutation function n times
  perms <- pbapply::pbreplicate(perm.test(data1=data1, data2=data2),
                                n=permutations, simplify=FALSE)

  # extract permutation distributions for each network statistic
  frob.norm.perms <- extract.property(perms, "frob.norm")

  weighted.density.perms <- extract.property(perms, "weighted.density.diff")

  weighted.cc.perms <- extract.property(perms, "weighted.cc.diff")

  strength.perms <- extract.property(perms, "strength.diff")

  edge.diff.perms <- extract.property(perms, "edge.diff")


  # calculate P values for global descriptors
  frob.norm.p <- one.sided.p.function(frob.norm.perms, emperical.frob.norm)

  weighted.density.p <- two.sided.p.function(weighted.density.perms, emperical.weighted.density.diff)

  weighted.cc.p <- two.sided.p.function(weighted.cc.perms, emperical.weighted.cc.diff)

  ####### produce output objects############

  # dissimilarities
  network.dissimilarities <- as.data.frame(matrix(0, nrow=1, ncol=4))
  colnames(network.dissimilarities) <- c("Dissimilarity Measure","Value","P value", "S value")

  network.dissimilarities$'Dissimilarity Measure' <- c("Frobenius Norm Dissimilarity")

  network.dissimilarities$Value <- emperical.frob.norm

  network.dissimilarities$`P value` <- frob.norm.p

  network.dissimilarities$`S value` <- -log2(network.dissimilarities$`P value`)

  # global descriptors
  global.results <- as.data.frame(matrix(0, nrow=2, ncol=6))
  colnames(global.results) <- c("Descriptor", "Net1", "Net2", "Difference",
                                "P value", "S value")

  global.results$Descriptor <- c("Weighted density",
                                 "Weighted Clustering")

  global.results$Net1[1] <- weighted.density(net1)
  global.results$Net2[1] <- weighted.density(net2)

  global.results$Net1[2] <- global.weighted.cc(net1)
  global.results$Net2[2] <- global.weighted.cc(net2)


  global.results$Difference <- c(emperical.weighted.density.diff,
                                 emperical.weighted.cc.diff)

  global.results$`P value` <- c(weighted.density.p,
                                weighted.cc.p)

  global.results$`S value` <- -log2(global.results$`P value`)


  ########. Node level descriptors #########

  # strength
  strength.differences <- as.data.frame(matrix(0, nrow = nodes, ncol = 6))
  colnames(strength.differences) <- c("Node", "Net1","Net2","Difference", "P value", "S value")
  strength.differences$Node <- colnames(data1)

  strength.differences$Net1 <- strength(net1)
  strength.differences$Net2 <- strength(net2)

  strength.differences$`Difference` <- emperical.strength.diff

  for(i in 1:nodes) {

    strength.differences$`P value`[i] <- two.sided.p.function(strength.perms[i,], strength.differences$Difference[i])

  }

  strength.differences$`S value` <- -log2(strength.differences$`P value`)

  ########### edge level ##################

  edge.differences <- as.data.frame(matrix(0, nrow = edges, ncol = 6))
  colnames(edge.differences) <- c("Edge", "Net1", "Net2", "Difference", "P value", "S value")
  pairs <- combn(colnames(data1), 2, FUN = function(x) paste(x, collapse = "-"), simplify = FALSE)
  pairs <- as.character(pairs)
  edge.differences$Edge <- pairs

  edge.differences$Net1 <- net1[lower.tri(net1)]
  edge.differences$Net2 <- net2[lower.tri(net2)]

  edge.differences$Difference <- emperical.edge.diff

  for(i in 1:edges) {

    edge.differences$`P value`[i] <- two.sided.p.function(edge.diff.perms[i,], edge.differences$Difference[i])

  }

  edge.differences$`S value` <- -log2(edge.differences$`P value`)

  # correction if requested
  if(adjust == "none") {

    edge.differences$P.adjusted <- NA

  } else {

    edge.differences$P.adjusted <- p.adjust(edge.differences$`P value`, method = adjust)

  }

  # create P value matrix of edge differences so can be used for fuzzy differential network
  differential.p.vals <-matrix(0,nrow=nodes,ncol=nodes)
  dimnames(differential.p.vals ) <- list(colnames(data1), colnames(data1))
  differential.p.vals [lower.tri(differential.p.vals )] <- edge.differences$`P value`
  differential.p.vals [upper.tri(differential.p.vals )] <- t(differential.p.vals )[upper.tri(differential.p.vals )]

  # create list to store permutation distributions
  perms <- list()

  perms[[1]] <- frob.norm.perms
  perms[[2]] <- weighted.density.perms
  perms[[3]] <- weighted.cc.perms
  perms[[4]] <- strength.perms
  perms[[5]] <- edge.diff.perms

  names(perms) <- c("Frobenius Norm Dissimarlity","Weighted Density",
                    "Weighted Clustering Coefficient",
                    "Node Strength","Edge Weight Differences")


  return(list(dissimilarity.results = network.dissimilarities,
              global.results = global.results,
              strength.results = strength.differences,
              edge.differences = edge.differences,
              perms = perms,
              differential.p.values = differential.p.vals))

}




#' Construct differential correlation network
#'
#' This function constructs the differential network from a compare.zero.order.networks
#' object. That is, the edges show dependencies which differ between two networks
#' at a given alpha or adjustment level.
#'
#' @param net this should be the compare.zero.order.networks object
#' @param threshold numerical value for the edge selection threshold
#' @param adjust if TRUE the adjusted P values in the P.adjusted column of the compare.zero.order.networks object will be used
#'
#' @return
#' \describe{
#'   \item{\code{structure}}{structure of the differential network}
#'   \item{\code{saturated.net}}{saturated differential network showing all edge differences}
#'   \item{\code{selected.net}}{weighted selected network (structure * saturated)}
#' }
#'
#' @examples
#' # example code
#' data(enrichment.data)
#'
#' #create datasets for each groups
#' data1 <- enrichment.data[enrichment.data$`housing condition` == 0, -1]
#' data2 <- enrichment.data[enrichment.data$`housing condition` == 1, -1]
#'
#' #estimate dcor networks for each group
#' net1 <- dcor.network(data1, select="saturated")
#' net2 <- dcor.network(data2, select="saturated")
#'
#' #perform network comparison analysis permutation test
#' #permutation replicates kept low here, increase for real test
#' test <- compare.zero.order.networks(data1=data1, data2=data2, network1=net1,
#' network2=net2, permutations=99, fdr=TRUE)
#'
#' #construct differential network
#' diff.network <- differential.network(net = test, select = "fdr", threshold = 0.1)
#'
#' #visualise differential network
#' qgraph::qgraph(diff.network$wadj, layout='circle',
#'            labels=colnames(data1), vsize=5,
#'            maximum=1, label.scale=FALSE,
#'            label.cex=0.5)
#'
#' @export


differential.network <- function(net, select = "sig", threshold = 0.05, adjust = FALSE) {

  # node name and number used for latter arguments
  node.names <- net$strength.results$Node
  node.number <- length(node.names)

  # construct saturated network
  differential.params <- net$edge.differences$Difference
  saturated <- matrix(0, nrow=node.number, ncol=node.number)
  dimnames(saturated) <- list(node.names, colnames(node.names))
  saturated[lower.tri(saturated)] <- differential.params
  saturated[upper.tri(saturated)] <- t(saturated)[upper.tri(saturated)]


  # select structure
  if(adjust == FALSE) edge.ind <- which(net$edge.differences$`P value` < threshold)
  if(adjust == TRUE) edge.ind <- which(net$edge.differences$P.adjusted < threshold)

  differential.params[-edge.ind] <- 0

  structure <- matrix(0, nrow=node.number, ncol=node.number)
  dimnames(structure) <- list(node.names, node.names)

  structure[lower.tri(structure)] <- differential.params
  structure[upper.tri(structure)] <- t(structure)[upper.tri(structure)]
  structure <- abs(sign(structure))

  # construct wadj
  wadj <- matrix(0, nrow=node.number, node.number)
  wadj <- structure * saturated

  return(list(structure = structure,
              saturated.net = saturated,
              selected.net = wadj))

}
