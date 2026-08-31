#' Global network density
#'
#' Computes the unweighted density of a network
#' (number of edges / total number of possible edges) and total number of edges.
#'
#' @param net The estimated network structure
#' @return Network density estimate
#' @export

unweighted.density <- function(net) {

  density <- mean(abs(net[lower.tri(net)]) > 0)
  total <- sum(abs(net[lower.tri(net)]) > 0)

  return(list(density = density,
              total = total))
}

#------------------------------------------------------------------------------#


#' Global weighted density
#'
#' Computes the weighted density/connectivity of a network. Sum of all absolute edge weights.
#'
#' @param net The estimated network structure
#' @return Network weighted density estimate
#' @export

weighted.density <- function(net) sum(abs(net[lower.tri(net)]))

#------------------------------------------------------------------------------#


#' Proportion positive edges.
#'
#' Computes the proportion of edges which have positives signs. Only relevant for signed networks.
#'
#' @param net The estimated network structure
#' @return Proportion of positive edges
#' @export

proportion.pos <- function(net) mean(net[lower.tri(net)] > 0)

#------------------------------------------------------------------------------#


#' Proportion negative edges.
#'
#' Computes the proportion of edges which have negative signs. Only relevant for signed networks.
#'
#' @param net The estimated network structure
#' @return Proportion of negative edges
#' @export

proportion.neg <- function(net) mean(net[lower.tri(net)] < 0)

#------------------------------------------------------------------------------#


#' Average clustering coefficient
#'
#' Uses \pkg{NetworkToolbox} to compute the average unweighted clustering coefficient
#'
#' @param net The estimated network structure
#' @return numeric average unweighted clustering coefficient
#'
#' #' @references Christensen, A. P. (2018). NetworkToolbox: Methods and measures for brain,
#' cognitive, and psychometric network analysis in R. The R Journal, 10, 422-439.
#' https://doi.org/10.32614/RJ-2018-065
#'
#' @export

global.cc <- function(net) NetworkToolbox::clustcoeff(net, weighted = FALSE)$CC

#------------------------------------------------------------------------------#


#' Average weighted clustering coefficient
#'
#' Uses \pkg{qgraph package} to compute the mean of the Zhang weighted clustering coefficients of each node.
#'
#' @param net the estimated network structure
#' @return average weighted clustering coefficient
#'
#' @references Sacha Epskamp, Angelique O. J. Cramer, Lourens J. Waldorp, Verena D. Schmittmann,
#' Denny Borsboom (2012). qgraph: Network Visualizations of Relationships in Psychometric
#' Data. Journal of Statistical Software, 48(4), 1-18. URL
#' http://www.jstatsoft.org/v48/i04/.
#'
#' @export

global.weighted.cc <- function(net) mean(qgraph::clustcoef_auto(net)$clustZhang)

#------------------------------------------------------------------------------#


#' Node degree
#'
#' Uses \pkg{NetworkToolbox} to compute the degree of each node in the network.
#' Only relevant in thresholded networks.
#'
#' @param net The estimated network structure
#' @return vector of the degree of each node.
#'
#' @references Christensen, A. P. (2018). NetworkToolbox: Methods and measures for brain,
#' cognitive, and psychometric network analysis in R. The R Journal, 10, 422-439.
#' https://doi.org/10.32614/RJ-2018-065
#'
#' @export

degree <- function(net) NetworkToolbox::degree(net)


#------------------------------------------------------------------------------#


#' Node strength
#'
#' Uses \pkg{NetworkToolbox} to compute the strength of each node in the network.
#' Only relevant in weighted networks.
#'
#' @param net The estimated network structure
#' @return vector of strength centrality of each node.
#' @references Christensen, A. P. (2018). NetworkToolbox: Methods and measures for brain,
#' cognitive, and psychometric network analysis in R. The R Journal, 10, 422-439.
#' https://doi.org/10.32614/RJ-2018-065
#' @export

strength <- function(net) NetworkToolbox::strength(net)


#------------------------------------------------------------------------------#


#' Frobenius norm dissimilarity
#'
#' Computes Frobenius norm using the function from Ulitzsch et al (2023) but expressed
#' as a dissimiliarity (1 - frobenius norm).
#'
#' @param net1 The estimated weighted network structure for group 1
#' @param net2 The estimated weighted network structure for group 2
#' @param p The number of nodes
#'
#' @return numeric value of the estimated Frobenius norm dissimilarity.
#'
#' @references Ulitzsch et al (2023) A graph theory based similarity metric enables
#' comparison of subpopulation psychometric networks. Psychological Methods.
#' Advance online publication. https://doi.org/10.1037/met0000625.
#'
#' @export

frob.norm.dis <- function(net1, net2,p){

  sF <- 1 - (1/(1+(norm(net1 - net2, type="F")/sqrt(p/2))))

  return(sF)

}


#------------------------------------------------------------------------------#


#' Hamming distance
#'
#' Computes the hamming distance between two unweighted undirected networks.
#' Only relevant for thresholded unweighted networks.
#'
#' @param net1 The estimated network structure for group 1
#' @param net2 The estimated network structure for group 2
#'
#' @return numeric value of the estimated Hamming dissimilarity.
#'
#' @export

hamming.distance <- function(net1, net2) {

  nodes <- ncol(net1)
  edges <- (nodes * (nodes-1)) / 2

  net1 <- sign(net1)
  net1 <- net1[lower.tri(net1)]

  net2 <- sign(net2)
  net2 <- net2[lower.tri(net2)]

  d <- sum(net1 != net2) / edges

  return(d)

}


#------------------------------------------------------------------------------#


#' Jaccard dissimilarity
#'
#' Computes the Jaccard index as a dissimilarity. Only relevant for thresholded
#' unweighted networks
#'
#' @param net1 The estimated network structure for group 1
#' @param net2 The estimated network structure for group 2
#'
#' @return numeric value of the estimated Jaccard dissimilarity.
#'
#' @export

jaccard.similarity <- function(net1, net2) {

  nodes <- ncol(net1)
  edges <- (nodes * (nodes-1)) / 2

  net1 <- sign(net1)
  net1 <- net1[lower.tri(net1)]

  net2 <- sign(net2)
  net2 <- net2[lower.tri(net2)]

  jaccard <- 1 - (sum(net1 & net2) / sum(net1 | net2))

  return(jaccard)

}
