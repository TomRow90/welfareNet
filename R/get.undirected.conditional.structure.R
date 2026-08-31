#' Get the DAG implied conditional dependence structure i.e. moralise a DAG
#'
#' This function takes a DAG (as a unweighted matrix; rows = from, columns = to) and uses
#' the \pkg{gRbase} R package to moralise the DAG and return the DAG implied undirected conditional
#' dependence structure as an unweighted undirected adjacency matrix.
#'
#' @param dag matrix where rows are "from" and columns are "to"
#' @param node.names character vector containing names for the nodes
#'
#' @return moral graph adjacency matrix i.e. unweighted undirected adjacency matrix of the DAG implied undirected conditional dependence structure
#'
#' @examples
#'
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
#' conditional.dependence.adj <- get.undirected.conditional.structure(dag = dag,
#'                                                                    node.names = node.names)
#' print(conditional.dependence.adj)
#'
#' @export

get.undirected.conditional.structure <- function(dag, node.names) {

  net <- gRbase::moralize(dag)
  dimnames(net) <- list(node.names, node.names)

  return(net)

}


