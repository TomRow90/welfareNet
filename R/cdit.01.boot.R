#' Estimate bootstrap stability of cdit.01.network
#'
#' This function takes a cdit.01.network object and performs bootstrap stability analysis
#' using the \pkg{boot} R package. Stability should not be interpreted as an inferential
#' probability. It simply represents the 'stability' of the algorithm selecting an edge
#' in bootstrap samples of the data. It is NOT, for example, a bayesian posterior probability
#' that the edge is truly present or absent.
#'
#' @param data data as data frame - must have column names
#' @param alpha the alpha level for the maximum P value or each individual test if non-rejection rate used
#' @param num.boots number of bootstraps to calculate P value (default = 1000) of the cdit
#' @param cores how many computer cores should be used when performing cdcor significance test
#'
#' @return
#' \describe{
#'   \item{\code{stability.results}}{data frame with the calculated stabilities}
#'   \item{\code{boot.obj}}{the object from the R package boot}
#' }
#'
#'
#' @examples
#' # load data
#' data(enrichment.data)
#'
#' # estimate cdit.01.network using maximum P value
#' # num.boots low here for speed but should be much higher
#' net <- cdit.01.network(data=enrichment.data[,-c(4,5)],
#'                        alpha=0.1,
#'                        dcor.permutations = 1000,
#'                        num.boots=99,
#'                        cores=1,
#'                        progress.bar = TRUE)
#'
#' # visualise network
#' shapes <- c("square", rep("circle",7))
#' colour <- c("lightblue", rep("white",6))
#' qgraph::qgraph(net$structure,
#'                layout='circle',
#'                labels=colnames(enrichment.data)[-c(4,5)],
#'                label.scale=FALSE,
#'                label.font=2,
#'                shape = shapes,
#'                color = colour,
#'                vsize=5,
#'                maximum=1,
#'                label.cex=0.5)
#'
#' # assess stability of algorithm under bootstrap replications
#' # again nBoots low here but should be higher e.g. 1000
#' stability <- cdit.01.boot(data = enrichment.data[,-c(4,5)],
#'                           net = net,
#'                           nBoots = 10,
#'                           cores = 10)
#'
#'  stability$stability.results
#'
#' @export

cdit.01.boot <- function(data, net, nBoots, cores) {

  # column name check
  if(is.null(colnames(data))) stop(paste("Please ensure data has column names"))

  # start progress bar
  pb <- txtProgressBar(min = 0, max = nBoots, style = 3)

  # values needed
  nodes <- ncol(data)
  edges <- nodes * (nodes - 1) / 2

  #initialise some arguments
  select <- net$structure
  alpha <- net$alpha
  num.boots <- net$num.boots

  #define estimated network
  selected.net <- net$structure

  # function to supply to boot
  boot.fun <- function(data, indices, alpha, dcor.permutations, num.boots, cores) {

    #pb bar
    setTxtProgressBar(pb, getTxtProgressBar(pb) + 1)

    # subset the data based on the bootstrap indices
    data <- data[indices,]

    # estimate network
    mod <- cdit.01.network(data,
                           alpha = alpha,
                           dcor.permutations = dcor.permutations,
                           num.boots = num.boots,
                           cores = cores,
                           progress.bar = FALSE)

    #return lower tri of selected estimates
    sel <- mod$structure[lower.tri(mod$structure)]

    return(sel)

  }

  # perform bootstraps
  boot.obj <- boot::boot(data,
                         statistic=boot.fun,
                         R=nBoots,
                         alpha = alpha,
                         dcor.permutations = dcor.permutations,
                         num.boots = num.boots,
                         cores = cores)

  #create summary dataframe from obtained boots
  stability.results <- as.data.frame(matrix(0, ncol=5, nrow=edges))
  colnames(stability.results) <- c("Edge", "Estimate", "Stability","Present.stability","Present.count")
  pairs <- combn(colnames(data), 2, FUN = function(x) paste(x, collapse = "-"), simplify = FALSE)
  pairs <- as.character(pairs)
  stability.results$Edge <- pairs
  stability.results$Estimate <- selected.net[lower.tri(selected.net)]
  stability.results$Stability <- NA
  stability.results$Present.stability <- NA
  stability.results$Present.count <- NA

  # compute proportions/stability
  for(i in 1:edges) {

    stability.results$Stability[i] <- sum(boot.obj$t[,i] == stability.results$Estimate[i]) / nBoots

    stability.results$Present.stability[i] <- sum(boot.obj$t[,i] == 1) / nBoots

    stability.results$Present.count[i] <- sum(boot.obj$t[,i] == 1)

  }

  close(pb)

  return(list(stability.results = stability.results,
              boot.object = boot.obj))
}

