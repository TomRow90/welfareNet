#' Extract perms
#'
#' Constructs the permuted null distribution for the requested network statistic / property.
#' Used in compare.zero.order.networks function.
#'
#' @param perms the permuted data object
#' @param property the network statistic to extract
#'
#' @return the permuted null distribution
#'
#' @export

extract.property <- function(perms, property) {

  sapply(perms, function(x) x[[property]])

}



#' One sided P value from permuted null distribution
#'
#' Calculates the one sided P value from the permuted null distribution. Used in
#' compare.zero.order.networks function.
#'
#' @param perms the permutation distribution
#' @param emp.diff the empirical estimate of the statistic
#'
#' @return the permutation test one sided P value
#'
#' @export

one.sided.p.function <- function(perms, emp.diff) {

  b <- sum(perms >= emp.diff)

  m <- length(perms)

  p <- (b + 1) / (m + 1)

  return(p)

}

#' Two sided P value from permuted null distribution
#'
#' Calculates the two sided P value from the permuted null distribution. Used in
#' compare.zero.order.networks function.
#'
#' @param perms the permutation distribution
#' @param emp.diff the empirical estimate of the statistic
#'
#' @return the permutation test two sided P value
#'
#' @export

two.sided.p.function <- function(perms, emp.diff) {

  b <- sum(abs(perms) >= abs(emp.diff))

  m <- length(perms)

  p <- (b + 1) / (m + 1)

  return(p)

}

