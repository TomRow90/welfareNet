#' Get the DAG implied zero-order dependence structure
#'
#' This function takes a DAG (as a unweighted matrix; rows = from, columns = to) and uses
#' dconnected function from the \pkg{dagitty} R package to return the DAG implied zero-order dependence structure
#' as an unweighted undirected adjacency matrix.
#'
#' @param dag matrix where columns are "from" and rows are "to"
#' @param node.names character vector containing names for the nodes
#'
#' @return unweighted undirected adjacency matrix of the DAG implied zero-order dependence structure
#'
#' @examples
#' # generate DAG
#' dag <- matrix(c(0,1,1,0,
#'                 0,0,0,1,
#'                 0,0,0,1,
#'                 0,0,0,0),
#'                 nrow = 4,
#'                 ncol = 4,
#'                 byrow = TRUE)
#'
#' node.names <- c("A","B","C","D")
#'
#' zero.order.adj <- get.zero.order.structure(dag = dag,
#'                                            node.names = node.names)
#' print(zero.order.adj)
#'
#' @export

get.zero.order.structure <- function(dag, node.names) {

  # checks
  if(!is.matrix(dag)) stop(paste("Error: please supply DAG as a matrix object"))

  if(is.null(dimnames(dag))) dimnames(dag) <- list(node.names,node.names)

  # first need to convert matrix to dagitty object
  edges <- which(dag != 0, arr.ind = TRUE)

  edge.strings <- apply(edges, 1, function(x) {
    paste0(rownames(dag)[x[1]], " -> ", colnames(dag)[x[2]])
  })

  dag <- dagitty::dagitty(
    paste0(
      "dag {\n",
      paste(edge.strings, collapse = "\n"),
      "\n}"))

  # used to construct edge list
  nodes <- length(node.names)
  edges <- nodes * (nodes - 1) / 2

  # names for each node pair
  node.pairs <- combn(node.names, 2, FUN = function(x) paste(x, collapse = "-"), simplify = FALSE)

  # df to store dconnected result of each edge
  marginal.df <- as.data.frame(matrix(NA, nrow=edges, ncol=2))
  colnames(marginal.df) <- c("edge","adjacency")
  marginal.df$edge <- node.pairs

  # loop through each node pair
  for(i in 1:edges) {

    vars <- stringr::str_split(marginal.df$edge[i], pattern = "-")
    X <- vars[[1]][1]
    Y <- vars[[1]][2]

    ifelse(dagitty::dconnected(dag, X,Y),
           marginal.df$adjacency[i] <- 1,
           marginal.df$adjacency[i] <- 0)

  }

  # convert edge list to adjacency matrix
  net <- matrix(0, nrow=nodes, ncol=nodes, dimnames = list(node.names,node.names))
  net[lower.tri(net)] <- marginal.df$adjacency
  net[upper.tri(net)] <- t(net)[upper.tri(net)]

  return(net)
}
