#' Non-paranormal data transformation
#'
#' This function takes raw non-Gaussian data and applies the non-paranormal transformation
#' from the \pkg{huge} R package. Categorical or discrete data should not supplied. Missing data can stay in
#' the supplied data frame with the NAs maintained in the returned transformed data.
#' Only supply the variables you want to transform because it will attempt the transformation
#' on all columns/variables.
#'
#' @param data data frame or matrix containing variables to transform
#'
#' @return a data frame of the same data set after npn transformation, retaining NAs
#'
#' @references Jiang H, Fei X, Liu H, Roeder K, Lafferty J, Wasserman L, Li X, Zhao T (2021).
#' huge: High-Dimensional Undirected Graph Estimation. doi:10.32614/CRAN.package.huge
#' R package version 1.3.5. https://CRAN.R-project.org/package=huge.
#'
#' @examples
#' # load data
#' data(enrichment.data)
#'
#' # remove binary housing condition variable
#' data <- enrichment.data[,-1]
#'
#' # transform all variables with npn
#' data.transform <- npn.transform(data)
#'
#' # visualise transformation
#' par(mfrow=c(2,1))
#' hist(data[,1], main = "raw data distribution")
#' hist(data.transform[,1], main = "npn transformed data distribution")
#'
#' @export

npn.transform <- function(data) {

  for(i in 1:ncol(data)) {

    na.ind <- which(is.na(data[,i]) == TRUE)

    if(length(na.ind) > 0) {

      transform <- huge::huge.npn(as.matrix(data[-na.ind,i]))

      data[-na.ind,i] <- as.numeric(transform)

    }

    if(length(na.ind) == 0) {

      transform <- huge::huge.npn(as.matrix(data[,i]))

      data[,i] <- as.numeric(transform)

    }

  }

  data <- as.data.frame(data)

  return(data)

}
