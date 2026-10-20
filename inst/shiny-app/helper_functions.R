######################################################################
#                                                                    #
#     helper functions called in welfareNet simulator shiny app.     #
#                                                                    #
######################################################################



# ---------------------------------------------------------
# Model argument definitions
# ---------------------------------------------------------

# this helper function helps display the arguments
# for each of the different estimators
# and gives the options the app makes available
model_args <- list(

  zero_order_network = list(

    method = list (
      label = "Dependence measure",
      description = "What dependence measure should define the edges?",
      choices = c("dcor","pearson","spearman","kendall")
    ),
    dcor.permutations = list(
      label = "Number of permutations",
      description = "How many permutations should be used in calculation of the P values? select any of these options if dcor not selected",
      choices = c(500,1000,10000)
    ),
    threshold = list(
      label = "alpha threshold",
      description = "What P value thresholds do you want to include?",
      choices = c(0.01,0.05,0.10,0.15,0.20)
    ),
    adjust = list(
      label = "P value adjustment method",
      description = "What P value adjustment methods do you want to include?",
      choices = c("none","fdr","BY")
    ),
    npn = list(
      label = "Data transform",
      description = "Should the non-paranormal (npn) transformation be applied?",
      choices = c("TRUE","FALSE")
    )
  ),

  cdit_01 = list(

    alpha = list(
      label = "P value threshold",
      description = "What maximum P value thresholds do you want to include?",
      choices = c(0.01,0.05,0.10,0.15,0.20)
    )
  ),

  non_reg_GGM = list(

    alpha = list(
      label = "P value threshold",
      description = "What P value thresholds do you want to include?",
      choices = c(0.01,0.05,0.10,0.15,0.20)
    ),
    method = list (
      label = "Dependence measure",
      description = "What dependence measure should define the edges?",
      choices = c("pearson","spearman","kendall")
    ),
    npn = list(
      label = "Data transform",
      description = "Should the non-paranormal (npn) transformation be applied?",
      choices = c("TRUE","FALSE")
    )
  ),

  reg_GGM = list(

    tuning = list(
      label = "Gamma tuning parameter",
      description = "What values of the EBIC gamma tuning parameter do you want to include?",
      choices = c(0,0.25,0.5)
    ),
    corMethod = list(
      label = "Correlation matrix",
      description = "What correlation matrix should be used? (npn = non-paranormal transform followed by pearson correlation)",
      choices = c("cor","spearman","npn")
    )
  ),

  reg_MGM = list(

    ruleReg = list(
      label = "Edge selection rule",
      description = "Which edge selection rules do you want to include?",
      choices = c("AND","OR")
    ),
    lambdaGam = list(
      label = "Gamma tuning parameter",
      description = "What values of the EBIC gamma tuning parameter do you want to include?",
      choices = c(0,0.25,0.5)
    ),
    npn = list(
      label = "Data transform",
      description = "Should the non-paranormal (npn) transformation be applied to the continuous nodes?",
      choices = c("TRUE","FALSE")
    )
  ),

  BGGM_GGM = list(

    iter = list(
      label = "Posterior samples",
      description = "How many posterior samples should be included in the estimated models?",
      choices = c(5000,10000,20000,30000,40000,50000)
    ),
    prior_sd = list(
      label = "Prior standard deviation",
      description = "What values of the prior standard deviation of the partial correlation matrix should be included?",
      choices = c(0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.5, 0.55, 0.6)
    ),
    bf.threshold = list(
      label = "Edge inclusion threshold",
      description = "What bayes factor edge inclusion thresholds do you want to include?",
      choices = c(1, 3, 10)
    )
  ),

  BDgraph_GGM = list(

    iter = list(
      label = "Posterior samples",
      description = "How many posterior samples should be included in the estimated models?",
      choices = c(5000,10000,20000,30000,40000,50000)
    ),
    burnin = list(
      label = "Burnin samples",
      description = "How many samples should be discarded as burnings?",
      choices = c(1000,5000,10000,20000)
    ),
    g.prior = list(
      label = "Prior probability of edge inclusion",
      description = "What values for the global prior for ege inclusion probabilities should be used?",
      choices = c(0.1,0.2,0.3,0.4,0.5,0.6)
    ),
    df.prior = list(
      label = "Prior degrees of freedom",
      description = "What values for the degrees of freedom on the G-wishart prior should be used?",
      choices = c(3,4)
    ),
    prob.threshold = list(
      label = "Probability threshold",
      description = "What values of the probability threshold should be used for edge inclusion?",
      choices = c(0.5,0.75,0.95)
    )
  ),

  BGGM_GCGM = list(

    iter = list(
      label = "Posterior samples",
      description = "How many posterior samples should be included in the estimated models?",
      choices = c(5000,10000,20000,30000,40000,50000)
    ),
    prior_sd = list(
      label = "Prior standard deviation",
      description = "What values of the prior standard deviation of the partial correlation matrix should be included?",
      choices = c(0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.5, 0.55, 0.6)
    ),
    bf.threshold = list(
      label = "Edge inclusion threshold",
      description = "What bayes factor edge inclusion thresholds do you want to include?",
      choices = c(1, 3, 10)
    )
  ),

  BDgraph_GCGM = list(
    iter = list(
      label = "Posterior samples",
      description = "How many posterior samples should be included in the estimated models?",
      choices = c(5000,10000,20000,30000,40000,50000)
    ),
    burnin = list(
      label = "Burnin samples",
      description = "How many samples should be discarded as burnings?",
      choices = c(1000,5000,10000,20000)
    ),
    g.prior = list(
      label = "Prior probability of edge inclusion",
      description = "What values for the global prior for ege inclusion probabilities should be used?",
      choices = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
    ),
    df.prior = list(
      label = "Prior degrees of freedom",
      description = "What values for the degrees of freedom on the G-wishart prior should be used?",
      choices = c(3,4)
    ),
    prob.threshold = list(
      label = "Probability threshold",
      description = "What values of the probability threshold should be used for edge inclusion?",
      choices = c(0.5,0.75,0.95)
    )
  ),

  BMGM = list(

    nburn = list(
      label = "Burnin samples",
      description = "How many samples should be discarded as burnins?",
      choices = c(1000,2000,5000,10000)
    ),
    nsample = list(
      label = "Posterior samples",
      description = "How many samples should be treated as draws from the posterior?",
      choices = c(5000,10000,20000,30000,40000,50000)
    ),
    v_0 = list(
      label = "v0 spike prior",
      description = "What values for the variance of the spike (v0) should be used?",
      choices = c(0.05,0.10,0.15,0.20)
    ),
    v_1 = list(
      label = "v1 slab prior",
      description = "what values for the variance of the slab (v1) should be used?",
      choices = c(1,2)
    ),
    pi_beta = list(
      label = "Prior probability of edge inclusion",
      description = "What values for the prior probability of edge inclusion should be used?",
      choices = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
    ),
    prob.threshold = list(
      label = "Probability threshold",
      description = "What values of the probability threshold should be used for edge inclusion?",
      choices = c(0.5,0.75,0.95)
    )
  )
)


performance_args <- list(

  true_positives = list(
    label = "True positives",
    description = "Number of correctly identified edges"
  ),

  false_positives = list(
    label = "False positives",
    description = "Number of edges included which are not in the true network"
  )
)


#------------------------------------------------------------------------------#
# these functions ensure the type arguments for MGM and BMGM
# are correctly formatted
#------------------------------------------------------------------------------#

mgm_type_conversion <- function(margins) {

  type <- margins
  level <- margins

  ind <- which(type == "norm")
  type[ind] <- "g"
  level[ind] <- 1

  ind <- which(type == "beta")
  type[ind] <- "g"
  level[ind] <- 1


  ind <- which(type == "gamma")
  type[ind] <- "g"
  level[ind] <- 1

  ind <- which(type == "exp")
  type[ind] <- "g"
  level[ind] <- 1

  ind <- which(type == "nbinom")
  type[ind] <- "p"
  level[ind] <- 1

  ind <- which(type == "pois")
  type[ind] <- "p"
  level[ind] <- 1

  ind <- which(type == "binary")
  type[ind] <- "b"
  level[ind] <- 2

  ind <- which(type == "ord")
  type[ind] <- "g"
  level[ind] <- 1

  level <- as.numeric(level)

  return(list(type = type,
              level = level))
}


bmgm_type_conversion <- function(margins) {

  type <- margins

  ind <- which(type == "norm")
  type[ind] <- "c"

  ind <- which(type == "beta")
  type[ind] <- "c"

  ind <- which(type == "gamma")
  type[ind] <- "c"

  ind <- which(type == "exp")
  type[ind] <- "c"

  ind <- which(type == "nbinom")
  type[ind] <- "z"

  ind <- which(type == "pois")
  type[ind] <- "d"

  ind <- which(type == "binary")
  type[ind] <- "m"

  ind <- which(type == "ord")
  type[ind] <- "c"

  return(type)
}

#------------------------------------------------------------------------------#
# this function ensures arguments for all selected models are in the right
# format for applying do.call to welfareNet::estimate.network
#------------------------------------------------------------------------------#

model_config_function <- function(model, args, margins) {

  if(model == "zero_order_network") {

    combined_arguments <- list(
      data = NULL,
      estimator = "zero_order_network",
      method = args$method,
      threshold = args$threshold,
      adjust = args$adjust,
      npn = args$npn
    )
  }

  if(model == "cdit_01") {

    combined_arguments <- list(
      data = NULL,
      estimator = "cdit_01",
      alpha = args$alpha,
      dcor.permutations = 1000,
      num.boots = 500,
      cores = 1,
      progress.bar = FALSE
    )
  }

  if(model == "non_reg_GGM") {

    combined_arguments <- list(
      data = NULL,
      estimator = "non_reg_GGM",
      alpha = args$alpha,
      method = args$method,
      npn = args$npn
    )
  }

  if(model == "reg_GGM") {

    combined_arguments <- list(
      data = NULL,
      estimator = "reg_GGM",
      tuning = args$tuning,
      corMethod = args$corMethod
    )
  }


  if (model == "reg_MGM") {

    type <- mgm_type_conversion(margins)

    combined_arguments <- list(
      data = NULL,
      estimator = "reg_MGM",
      ruleReg = args$ruleReg,
      lambdaGam = args$lambdaGam,
      npn = args$npn,
      type = type$type,
      level = type$level
    )
  }

  if(model == "BGGM_GGM") {

    combined_arguments <- list(
      data = NULL,
      estimator = "BGGM_GGM",
      iter = args$iter,
      prior_sd = args$prior_sd,
      bf.threshold = args$bf.threshold
    )
  }

  if(model == "BDgraph_GGM") {

    combined_arguments <- list(
      data = NULL,
      estimator = "BDgraph_GGM",
      iter = args$iter,
      burnin = args$burnin,
      g.prior = args$g.prior,
      df.prior = args$df.prior,
      prob.threshold = args$prob.threshold
    )
  }

  if(model == "BGGM_GCGM") {

    combined_arguments <- list(
      data = NULL,
      estimator = "BGGM_GCGM",
      iter = args$iter,
      prior_sd = args$prior_sd,
      bf.threshold = args$bf.threshold
    )
  }

  if(model == "BDgraph_GCGM") {

    combined_arguments <- list(
      data = NULL,
      estimator = "BDgraph_GCGM",
      iter = args$iter,
      burnin = args$burnin,
      g.prior = args$g.prior,
      df.prior = args$df.prior,
      prob.threshold = args$prob.threshold
    )
  }

  if (model == "BMGM") {

    combined_arguments <- list(
      data = NULL,
      estimator = "BMGM",
      nburn = args$nburn,
      nsample = args$nsample,
      v_0 = args$v_0,
      v_1 = args$v_1,
      pi_beta = args$pi_beta,
      prob.threshold = args$prob.threshold,
      type = bmgm_type_conversion(margins)
    )

  }

  return(combined_arguments)
}

#------------------------------------------------------------------------------#
# this function calculates power for each sample size
#------------------------------------------------------------------------------#


power_fun <- function(df, measure, target) {

  temp <- tapply(df[[measure]], df$sample_size, function (x) mean(x >= target))

  if(measure == "false_positives") {

    temp <- tapply(df[[measure]], df$sample_size, function (x) mean(x <= target))

  }

  df <- as.data.frame(cbind(as.numeric(names(temp)), temp))

  colnames(df) <- c("sample_size", "power")

  return(df)

}


#------------------------------------------------------------------------------#
# this function fits the monotonic i spline with LOOCV selecting knots/df
#------------------------------------------------------------------------------#

# set up with help from info from this stackexchange post:
# https://stats.stackexchange.com/questions/519465/how-to-correctly-use-i-splines-for-monotone-non-decreasing-increasing-regressio

spline_fun <- function(sample_size, performance, min_sample_size, max_sample_size, direction) {

  # degree 3 = cubic spline
  degree <- 3

  n <- length(sample_size) - 2 # - 2 because we will be using LOOCV

  # max knots
  min_df <- degree + 1
  max_df <- n

  # MSE vector
  MSE <- rep(NA, length(min_df:max_df))

  # look through different degrees of freedom / knot numbers
  for (k in min_df:max_df) {

    errors <- rep(NA, n)

    # find optimal
    for (i in 1:n) {

      # leave-one-out split
      x_train <- sample_size[-i]
      y_train <- performance[-i]
      x_test <- sample_size[i]
      y_test <- performance[i]

      # create the I-spline basis matrix H
      ispline <- splines2::iSpline(x_train, df = k, degree = degree, intercept = TRUE)

      ispline <- cbind(1, ispline)

      # creating `D` matrix and `d` vector.
      d_mat <- crossprod(ispline, ispline)
      d_vec <- crossprod(ispline, y_train)

      # setting equality constraints
      if(direction == "non_decreasing") {

        a_mat <- diag(1, ncol(ispline))

      } else {
        if(direction == "non_increasing") {

          a_mat <- diag(-1, ncol(ispline))

        }
      }

      b_vec <- rep(0, ncol(ispline))

      # freeing the first parameter/intercept.
      a_mat[1, 1] <- 0

      # solving the problem.
      qp_solve <- quadprog::solve.QP(Dmat = d_mat,
                                     dvec = d_vec,
                                     Amat = t(a_mat),
                                     bvec = b_vec)$solution

      # full range of sample sizes
      Ns <- min_sample_size:max_sample_size

      # create I-spline basis for the full range
      full_spline <- splines2::iSpline(x = Ns,
                                       df=k,
                                       degree = degree,
                                       intercept = TRUE)

      # add the same intercept column you used before
      full_spline <- cbind(1, full_spline)

      # interpolated statistics
      g_hat <- full_spline %*% qp_solve

      # store predictions in data frame
      d <- as.data.frame(cbind(Ns,g_hat))
      colnames(d) <- c("Ns","g_hat")

      # find x value corresponding to test prediction
      ind <- which(d[,1] == x_test)

      # predicted value
      y_pred <- d[ind,2]

      # MSE
      loocv_error <- (y_pred - y_test)^2

      # return MSE and store
      errors[i] <- loocv_error

    }

    MSE[k-3] <- mean(errors)

  }

  # find df which minimise mean squared error in LOOCV
  best_df <- which.min(MSE)

  # refit based on best df
  df_range <- min_df:max_df
  df <- df_range[best_df]

  # create the I-spline basis matrix H
  ispline <- splines2::iSpline(x = sample_size,
                               df = df,
                               degree = degree,
                               intercept = TRUE)

  ispline <- cbind(1, ispline)

  # creating `D` matrix and `d` vector.
  d_mat <- crossprod(ispline, ispline)
  d_vec <- crossprod(ispline, performance)

  # setting equality constraints
  if(direction == "non_decreasing") {

    a_mat <- diag(1, ncol(ispline))

  } else {
    if(direction == "non_increasing") {

      a_mat <- diag(-1, ncol(ispline))

    }
  }

  b_vec <- rep(0, ncol(ispline))

  # freeing the first parameter/intercept
  a_mat[1, 1] <- 0

  # solving the problem
  qp_solve <- quadprog::solve.QP(Dmat = d_mat,
                                 dvec = d_vec,
                                 Amat = t(a_mat),
                                 bvec = b_vec)$solution

  # full range of sample sizes
  Ns <- min_sample_size:max_sample_size

  # create I-spline basis for the full range
  full_spline <- splines2::iSpline(x = Ns,
                                   df = df,
                                   degree = degree,
                                   intercept = TRUE)

  # add the same intercept column used before
  full_spline <- cbind(1, full_spline)

  # interpolated statistics
  g_hat <- full_spline %*% qp_solve

  # return fitted spline as dataframe
  d <- as.data.frame(cbind(Ns,g_hat))
  colnames(d) <- c("x","y_pred")


  return(d)

}

#------------------------------------------------------------------------------#
# function to fit scams for for false positives
#------------------------------------------------------------------------------#

scam_fun <- function(sample_size, performance, max_sample_size) {

  #---------- first try fitting increasing spline -----------#

    # define candidate k values
    k_vals <- seq(6, (length(sample_size)-1), 1)

     # fit models and store AICs
      aic_list <- sapply(k_vals, function(k_val) {
        fit <- scam::scam(performance ~ s(sample_size, bs = "mpi", k = k_val))
        AIC(fit)
      })

     # best k
     best_k <- k_vals[which.min(aic_list)]

     # refit best k
     final_increasing_fit <- scam::scam(performance ~ s(sample_size, bs="miso",
                                                        k=best_k))

     #---------- next try fitting decreasing spline -----------#

     # fit models and store AICs
     aic_list <- sapply(k_vals, function(k_val) {
       fit <- scam::scam(performance ~ s(sample_size, bs = "mpd", k = k_val))
       AIC(fit)})

      # best k
      best_k <- k_vals[which.min(aic_list)]

      final_decreasing_fit <- scam::scam(performance ~ s(sample_size, bs="mpd",
                                                         k=best_k))

      # --------- compare the increasing and decreasing fits --------#

      comp <- AIC(final_increasing_fit, final_decreasing_fit)

      # return depending on which fit is best
      if(comp$AIC[1] < comp$AIC[2]) {

        x_grid <- data.frame(sample_size = seq(0, max_sample_size, by = 1))

        y_pred <- predict(final_increasing_fit, newdata = x_grid)

        d <- as.data.frame(cbind(x_grid,y_pred))
        colnames(d) <- c("x","y_pred")

      }

      if(comp$AIC[2] < comp$AIC[1]) {

        x_grid <- data.frame(sample_size = seq(0, max_sample_size, by = 1))

        y_pred <- predict(final_decreasing_fit, newdata = x_grid)

        d <- as.data.frame(cbind(x_grid,y_pred))
        colnames(d) <- c("x","y_pred")

      }

     return(d)
}


#------------------------------------------------------------------------------#
# this functions gets the sample size of the spline
# at the target performance measure
#------------------------------------------------------------------------------#

get_sample_size <- function(df, target) {

  closest <- which.min(abs(df$y_pred - target))

  sample_size <- round(df$x[closest])

  return(sample_size)

}

#------------------------------------------------------------------------------#
# this function gets the false positive constraint power
#------------------------------------------------------------------------------#

get_false_positive_power <- function(df, target) {

  y_ind <- which(df$x == target)

  spec_power <- round(df$y_pred[y_ind],2)

  return(spec_power)
}

