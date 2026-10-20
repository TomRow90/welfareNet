##############################################
#
# PMRF network estimation recommender R shiny app
# for animal behaviour and welfare
# data
#
#############################################

# Load required R packages
library(shiny)
library(shinythemes)
library(shinyMatrix)
library(ggplot2)
library(purrr)
library(patchwork)
library(qgraph)
library(parSim)

#source helper file
source('helper_functions.R', local = TRUE)


# ---------------------------------------------------------
# UI
# ---------------------------------------------------------

ui <- fluidPage(theme = shinytheme("sandstone"),
                # navigation bar 1, welcome
                navbarPage(
                  "Network recommender for behaviour and welfare",
                  tabPanel("Introduction",
                           sidebarPanel(
                             width = 12,
                             p("Welcome to the network estimation recommender app. This app was made by Tom Rowland,
                               and is aimed to help researchers decide which PMRF (undirected conditional dependence network)
                               estimation method to use in their projects and what sample sizes may be required. It is based
                               on the Monte Carlo power simulation framework introduced by Constantin et al (2023). Users are
                               walked through each step to provide all the necessary inputs, and the app then returns power curves
                               for each estimator to achieve a desired number of true positives, while constraining false positives
                               to a desired number. This should help researchers decide which estimation method is likely best
                               suited to their situation and the approximate sample size required under the assumption of the
                               data generating network"),
                             p("Panels in this app:"),
                             tags$ul(
                               tags$li(tags$b("Introduction (this panel):"),"Overview of the app"),
                               tags$li(tags$b("Recommender:"),"Can be used to recommend estimators based on the given inputs")
                             ) # sidebarPanel
                           )
                  ), # navigation bar 2, network simulator
                  tabPanel("Estimator Recommender",
                           fluidPage(

                             # first sidebar panel: network inputs
                             sidebarPanel(
                               width = 12,
                               tags$h3("Input Network:"),
                               tags$h4("Number of Nodes"),
                               tags$h5("How many variables/nodes are in your network of interest?"),
                               numericInput("num_nodes", NULL, 4, min = 1, max = 50),
                               tags$h4("Node names"),
                               textInput("node_names", "What are your variable/node names? (no spaces allowed) e.g. fear,aggression,repetitive_beh", "V1,V2,V3,V4"),
                               tags$h4("Input Signed Adjacency Matrix:"),
                               tags$h5("Enter 1 for positive conditional dependences, and -1 for negative conditional dependencies.
                                       Leave conditionally independent nodes as 0"),
                               uiOutput("matrix_ui"),
                               tags$h4("Minimum Starting Absolute Partial Correlation"),
                               numericInput("min_pcor", "Minimum Absolute Partial Correlation", 0.5, min = 0, max = 1),
                               tags$h4("Maximum Starting Absolute Partial Correlation"),
                               numericInput("max_pcor", "Maximum Absolute Partial Correlation", 1, min = 0, max = 1),
                               tags$h4("Constant: larger values produce weaker partial correlations, values closer to 1 produce larger partial correlations"),
                               numericInput("constant", "Constant for GGM generation", 1.5, min = 1.1, max = 10),
                               actionButton("plot_network", "Plot Network")
                             ),

                             # second sidebar panel: network plot
                             sidebarPanel(
                               width = 12,
                               tags$h3("Network Plot"),
                               plotOutput(outputId = "pcor_plot", width = "60%")
                             ),

                             # third sidebar panel: marginal node distributions
                             sidebarPanel(
                               width = 12,
                               tags$h4("Specify the Distributional Form of Nodes"),
                               tags$h5("norm = Gaussian/Normal distribution"),
                               tags$h5("beta = Beta distribution: continuous numbers within (not including) 0 and 1 that can take a variety of skewed shapes"),
                               tags$h5("exp = Exponential: continuous distribution taking any positive value, cannot take a negative value. Can be heavily right skewed"),
                               tags$h5("pois = Poisson: discrete distribution, only taking positive integers. Typically used for count data without zero inflation"),
                               tags$h5("nbinom = Negative Binomial: discrete distribution only taking positive integers. Can takes shapes much more heavily right skewed compared to Poisson"),
                               tags$h5("gamma = Gamma: continuous distribution, only takes positive values, can be heavily right skewed"),
                               tags$h5("binary = binary/binomial: binary (0,1) data are generated by thresholding an underlying normal distribution"),
                               tags$h5("ord = Ordinal: categorical data with a meaningful order. The categories are created by thresholding a normal distribution"),
                               textInput("data_distributions", "Specify Distributions: input the distributions in the node order specified and separate each distribution by commas WITHOUT a space e.g. norm,beta,beta,pois,gamma", "norm,norm,norm,norm"),
                               actionButton("start_dist", "Start defining distributions"),
                               uiOutput("dist_single_ui"),
                               plotOutput("dist_plot"),
                               actionButton("prev_dist", "Previous"),
                               actionButton("next_dist", "Next"),
                               actionButton("submit_all", "Submit All")
                             ),

                             # fourth sidebar panel: which estimators to use
                             sidebarPanel(
                               width = 12,
                               tags$h4("Which models do you want to test the performance of?"),
                               tags$h5("zero_order_network = as name indicates, from distance, pearson, spearman or kendall measures"),
                               tags$h5("cdit_01 = 01-graph network algorithm using distance correlation and conditional distance correlation tests"),
                               tags$h5("non_reg_GGM = non-regularised Gaussian Graphical verification_model using partial correlation hypothesis tests for edge selection"),
                               tags$h5("reg_GGM = EBIC LASSO regularised Gaussian Graphical verification_model from bootnet R package"),
                               tags$h5("reg_MGM = EBIC LASSO regularised Mixed Graphical verification_model from mgm R package"),
                               tags$h5("BGGM_GGM = Bayesian Gaussian Graphical verification_model from BGGM R package"),
                               tags$h5("BDgraph_GGM = Bayesian Gaussian Graphical verification_model from BDgraph R package"),
                               tags$h5("BGGM_GCGM = Bayesian Gaussian Copula Graphical verification_model from BGGM R package"),
                               tags$h5("BDgraph_GCGM = Bayesian Gaussian Copula Graphical verification_model from BDgraph R package"),
                               tags$h5("BMGM = Bayesian Mixed Graphical verification_model from BMGM R package"),
                               selectInput("models", "Select (multiple options allowed):",
                                           choices = c("zero_order_network",
                                                       "cdit_01",
                                                       "non_reg_GGM",
                                                       "reg_GGM",
                                                       "reg_MGM",
                                                       "BGGM_GGM",
                                                       "BDgraph_GGM",
                                                       "BGGM_GCGM",
                                                       "BDgraph_GCGM",
                                                       "BMGM"
                                           ),
                                           multiple = TRUE),
                               uiOutput("model_arguments"),
                             ),

                             # fifth side bar panel: what sample sizes
                             sidebarPanel(
                               width = 12,
                               tags$h4("What range of sample sizes should performance be simulated between?"),
                               numericInput(
                                 "min_sample_size",
                                 "Specify minimum sample size",
                                 value = 20,
                                 min = 1
                               ),
                               numericInput(
                                 "max_sample_size",
                                 "Specify maximum sample size",
                                 value = 200,
                                 min = 1
                               ),
                               numericInput(
                                 "by_sample_size",
                                 "Specify sample size gap",
                                 value = 20,
                                 min = 1
                               ),
                             ),

                             # sixth side bar panel: desired power and performance measures
                             sidebarPanel(
                               width = 12,
                               tags$h4("What is your desired power for the performance measures"),
                               numericInput("desired_power", NULL, value=0.8, min=0.2, max=1),
                             checkboxGroupInput(
                               inputId = "performance_measures",
                               label = "Which performance measures do you want to include?",
                               choices = setNames(
                                 names(performance_args),
                                 sapply(performance_args, `[[`, "label")
                               )
                               ),
                             uiOutput("performance_values"),
                             ),

                             # seventh side bar panel: number of computer cores and simulation reps
                             sidebarPanel(
                               width = 12,
                               tags$h4("How many computer cores should be used for the simulation?"),
                               numericInput("cores", NULL, value=1, min=1, max=16),
                               tags$h4("How many repetitions of each sample size (for each estimator) should be performed?"),
                               numericInput("reps", NULL, value=50, min=25, max=1000)
                             ),

                             # eighth side bar panel: review and start simulation
                             sidebarPanel(
                               width = 12,
                               tags$h4("Review Your Inputs"),
                               tags$h5("If these are not displayed here, make sure you have clicked submit all on the distributions"),
                               verbatimTextOutput("review_text"),
                               actionButton("run_sim", "Run Simulations", class = "btn-primary")
                             ),

                             # ninth side bar panel: power curve plots
                             sidebarPanel(
                               width = 12,
                               tags$h3("Power Curve Plots"),
                               tags$h4("True Positives"),
                               tags$h5("Red dotted line shows sample size required to achieve the desired power for the desired true positives performance"),
                               tags$h5("If the horizontal and vertical red dotted lines meet in the top right corner not on the fitted blue line then the
                                       maximum sample size in your selected range is not sufficient to achieve your desired power"),
                               plotOutput("true_positives_results_plot", height="600px"),
                               tags$h4("False Positives"),
                               tags$h5("Red dotted line shows the power achieved to constrain false positives to the desired level at the sample size recommended from the true positives. Users should check
                                       this meets the desired power level"),
                               plotOutput("false_positives_results_plot", height="600px")
                             ),

                             # tenth sidebar panel: Which estimators to use for verification
                             sidebarPanel(
                               width = 12,
                               tags$h4("Which model do you want to use for verification?"),
                               tags$h5("zero_order_network = as name indicates, from distance, pearson, spearman or kendall measures"),
                               tags$h5("cdit_01 = 01-graph network algorithm using distance correlation and conditional distance correlation tests"),
                               tags$h5("non_reg_GGM = non-regularised Gaussian Graphical verification_model using partial correlation hypothesis tests for edge selection"),
                               tags$h5("reg_GGM = EBIC LASSO regularised Gaussian Graphical verification_model from bootnet R package"),
                               tags$h5("reg_MGM = EBIC LASSO regularised Mixed Graphical verification_model from mgm R package"),
                               tags$h5("BGGM_GGM = Bayesian Gaussian Graphical verification_model from BGGM R package"),
                               tags$h5("BDgraph_GGM = Bayesian Gaussian Graphical verification_model from BDgraph R package"),
                               tags$h5("BGGM_GCGM = Bayesian Gaussian Copula Graphical verification_model from BGGM R package"),
                               tags$h5("BDgraph_GCGM = Bayesian Gaussian Copula Graphical verification_model from BDgraph R package"),
                               tags$h5("BMGM = Bayesian Mixed Graphical verification_model from BMGM R package"),
                               selectInput("verification_model", "Select (multiple options allowed):",
                                           choices = c("zero_order_network",
                                                       "cdit_01",
                                                       "non_reg_GGM",
                                                       "reg_GGM",
                                                       "reg_MGM",
                                                       "BGGM_GGM",
                                                       "BDgraph_GGM",
                                                       "BGGM_GCGM",
                                                       "BDgraph_GCGM",
                                                       "BMGM"
                                           ),
                                          ),
                               uiOutput("verification_arguments"),

                             ),

                             # eleventh side bar panel - verify sample size
                             sidebarPanel(
                               width = 12,
                               tags$h4("What sample size do you want to verify?"),
                               numericInput("verification_sample_size",
                               "What sample size do you want to verify?",
                               value = NULL,
                               min = 1)
                             ),

                             # twelth side bar panel - verification performance measures
                             sidebarPanel(
                               width = 12,
                               tags$h4("Verification performance targets"),
                             numericInput(
                               "verification_true_positives",
                               "True positives target",
                               value = NULL,
                               min = 1),

                             numericInput(
                               "verification_false_positives",
                               "False positives target",
                               value = NULL,
                               min = 0
                             )
                             ),

                             # thirteenth side bar panel - verification repetitions and cores
                             sidebarPanel(
                               width = 12,
                               tags$h4("How many repetitions should be performed for verification?"),
                               tags$h5("This should be very high e.g. at least 1000, larger if possible"),
                             numericInput(
                               "verification_reps",
                               "Number of repetitions",
                               value = 1000,
                               min = 1
                             ),

                             tags$h4("How many cores should be used for verification?"),
                             numericInput(
                               "verification_cores",
                               "Number of cores",
                               value = 1,
                               min = 1
                             ),

                             actionButton(
                               "run_verification_sim",
                               "Run Verification Simulation",
                               class = "btn-primary"
                             )

                             ),

                             # fourteenth side bar panel: verification simulation results
                             sidebarPanel(
                               width = 12,
                               tags$h4("Verification results"),
                               tags$h5("Results for the verification simulation will be printed below:"),
                               verbatimTextOutput("verification_power")
                             )
                             )
                           ),
                  )
                )



# ---------------------------------------------------------
# Server
# ---------------------------------------------------------

server <- function(input, output) {

  # dynamically render matrix input whose dimensions depend on the number of nodes
  output$matrix_ui <- renderUI({
    num_nodes <- input$num_nodes
    node_names <- strsplit(input$node_names, ",")[[1]]

    # create a default matrix filled with zeros
    defaultMatrix <- matrix(0, nrow = num_nodes, ncol = num_nodes)
    dimnames(defaultMatrix) <- list(node_names, node_names)
    matrixInput("matrix_input", value = defaultMatrix)
  })

  # generate valid true pcor network given input signed adjacency
  true_pcor <- eventReactive(input$plot_network, {

    req(input$matrix_input,
        input$min_pcor,
        input$max_pcor,
        input$constant,
        input$node_names)

    # coerce matrix values to numeric
    mat <- matrix(as.numeric(input$matrix_input),
                  nrow = nrow(input$matrix_input),
                  ncol = ncol(input$matrix_input))
    lower <- input$min_pcor
    upper <- input$max_pcor
    constant <- input$constant

    # generate pcors from signed adjacency
    true_net <- welfareNet::adj.to.pcor(mat, parRange=c(lower, upper), constant=constant)
  })

  # plot the true partial correlation structure (GGM)
  output$pcor_plot <- renderPlot({

    req(true_pcor(), input$node_names)

    node_names <- strsplit(input$node_names, ",")[[1]]

    qgraph(true_pcor(),
           theme = "colorblind",
           layout = "circle",
           edge.labels = TRUE,
           edge.label.cex=1.5,
           vsize = 4,
           labels = node_names,
           label.scale=FALSE)
  })


  # next section plots and stores the marginal node distribution inputs
  dist_list <- reactiveVal(NULL)

  observeEvent(input$start_dist, {
    req(input$data_distributions)
    dists <- strsplit(input$data_distributions, ",")[[1]]
    dists <- trimws(dists)
    dist_list(dists)
  })

  # define objects to work through each data distribution
  current_node <- reactiveVal(1)
  all_params <- reactiveVal(list())
  ordinal_cut_store <- reactiveVal(list())
  binary_cut_store <- reactiveVal(list())

  # define the distributions for each specified distribution
  output$dist_single_ui <- renderUI({
    req(dist_list())
    i <- current_node()
    dist <- dist_list()[i]
    ns <- paste0("node_", i)

    switch(dist,
           norm = tagList(
             tags$h4(paste("Node", i, "- Gaussian")),
             sliderInput(paste0(ns, "_mean"), "Mean", min = 0, max = 1000, value = 0),
             sliderInput(paste0(ns, "_sd"), "SD", min = 0.1, max = 500, value = 1)
           ),
           beta = tagList(
             tags$h4(paste("Node", i, "- Beta")),
             sliderInput(paste0(ns, "_shape1"), "shape1", min = 0.1, max = 100, value = 2),
             sliderInput(paste0(ns, "_shape2"), "shape2", min = 0.1, max = 100, value = 5)
           ),
           exp = tagList(
             tags$h4(paste("Node", i, "- Exponential")),
             sliderInput(paste0(ns, "_rate"), "Rate", min = 0.1, max = 10, value = 1)
           ),
           pois = tagList(
             tags$h4(paste("Node", i, "- Poisson")),
             sliderInput(paste0(ns, "_lambda"), "Lambda", min = 1, max = 100, value = 5)
           ),
           nbinom = tagList(
             tags$h4(paste("Node", i, "- Negative Binomial")),
             sliderInput(paste0(ns, "_size"), "Size", min = 0.1, max = 100, value = 4),
             sliderInput(paste0(ns, "_prob"), "Probability", min = 0, max = 1, value = 0.2)
           ),
           gamma = tagList(
             tags$h4(paste("Node", i, "- Gamma")),
             sliderInput(paste0(ns, "_shape"), "shape", min = 0.1, max = 100, value = 4),
             sliderInput(paste0(ns, "_rate"), "rate", min = 0.1, max = 10, value = 1)
           ),
           binary = tagList(
             tags$h4(paste("Node", i, "- Binary")),
             numericInput(paste0(ns, "_levels"), "Number of Levels", min = 2, max = 2, value = 2),
             uiOutput(paste0("cut_sliders_", i))
           ),
           ord = tagList(
             tags$h4(paste("Node", i, "- Ordinal")),
             numericInput(paste0(ns, "_levels"), "Number of Levels", min = 2, max = 10, value = 4),
             uiOutput(paste0("cut_sliders_", i))
           ),
           tags$p("Unsupported distribution")
    )
  })

  # for ordinal and binary variables we apply thresholding
  observe({

    req(dist_list())
    i <- current_node()
    dist <- dist_list()[i]
    if (!(dist %in% c("ord", "binary"))) return()

    ns <- paste0("node_", i)

    if(dist == "ord") levels <- input[[paste0(ns, "_levels")]]
    if(dist == "binary") levels <- 2
    if (is.null(levels)) return()

    output[[paste0("cut_sliders_", i)]] <- renderUI({
      n_cuts <- levels - 1
      slider_list <- lapply(seq_len(n_cuts), function(k) {
        sliderInput(
          inputId = paste0(ns, "_cut", k),
          label = paste("Cut", k),
          min = -3,
          max = 3,
          value = round(qnorm(k / (n_cuts + 1)), 2),
          step = 0.1
        )
      })
      do.call(tagList, slider_list)
    })
  })

  # plot the distribution
  output$dist_plot <- renderPlot({
    req(dist_list())
    i <- current_node()
    dist <- dist_list()[i]
    ns <- paste0("node_", i)

    dist_data <- switch(dist,
                        norm = rnorm(100000, input[[paste0(ns, "_mean")]], input[[paste0(ns, "_sd")]]),
                        beta = rbeta(100000, input[[paste0(ns, "_shape1")]], input[[paste0(ns, "_shape2")]]),
                        exp = rexp(100000, input[[paste0(ns, "_rate")]]),
                        pois = rpois(100000, input[[paste0(ns, "_lambda")]]),
                        nbinom = rnbinom(100000, input[[paste0(ns, "_size")]], input[[paste0(ns, "_prob")]]),
                        gamma = rgamma(100000, input[[paste0(ns, "_shape")]], input[[paste0(ns, "_rate")]]),
                        binary = {
                          levels <- input[[paste0(ns, "_levels")]]
                          if (is.null(levels)) return(NULL)
                          cuts <- sapply(1:(levels - 1), function(k) input[[paste0(ns, "_cut", k)]])
                          cuts <- sort(c(-Inf, cuts, Inf))  # ensure full range
                          binary_data <- cut(rnorm(100000), breaks = cuts, include.lowest = TRUE, labels = FALSE)
                          binary_data
                        },
                        ord = {
                          levels <- input[[paste0(ns, "_levels")]]
                          if (is.null(levels) || levels < 2) return(NULL)
                          cuts <- sapply(1:(levels - 1), function(k) input[[paste0(ns, "_cut", k)]])
                          cuts <- sort(c(-Inf, cuts, Inf))  # ensure full range
                          ordinal_data <- cut(rnorm(100000), breaks = cuts, include.lowest = TRUE, labels = FALSE)
                          ordinal_data
                        },
                        NULL
    )

    # bar plots if binary or ordinal
    if (!is.null(dist_data)) {

      if(!(dist %in% c("ord", "binary"))) {

        hist(dist_data,
             main = paste("Node", i, "-", dist, "\n",
                          "mean = ", round(mean(dist_data),2)," ; ",
                          "sd = ", round(sd(dist_data),2), " ; ",
                          "var = ", round(var(dist_data),2)),
             col = "steelblue",
             xlab = "Value")

      } else {

        # plot discrete data as barplot of proportions
        prop_table <- prop.table(table(dist_data))

        barplot(prop_table, ylab = "Proportion",  main = paste("Node", i, "-", dist), col = "steelblue")
      }

    }
  })


  # move to next node
  observeEvent(input$next_dist, {
    isolate({
      i <- current_node()
      if (i < length(dist_list())) current_node(i + 1)
    })
  })

  # go back if requested
  observeEvent(input$prev_dist, {
    isolate({
      i <- current_node()
      if (i > 1) current_node(i - 1)
    })
  })

  # submit all distributions and store parameters
  observeEvent(input$submit_all, {
    params <- list()
    ordinal_cuts <- list()
    binary_cuts <- list()

    for (i in seq_along(dist_list())) {
      dist <- dist_list()[i]
      ns <- paste0("node_", i)

      params[[i]] <- switch(dist,
                            norm = list(mean = input[[paste0(ns, "_mean")]], sd = input[[paste0(ns, "_sd")]]),
                            beta = list(shape1 = input[[paste0(ns, "_shape1")]], shape2 = input[[paste0(ns, "_shape2")]]),
                            exp = list(rate = input[[paste0(ns, "_rate")]]),
                            pois = list(lambda = input[[paste0(ns, "_lambda")]]),
                            nbinom = list(size = input[[paste0(ns, "_size")]], prob = input[[paste0(ns, "_prob")]]),
                            gamma = list(shape = input[[paste0(ns, "_shape")]], rate = input[[paste0(ns, "_rate")]]),
                            binary = list(mean = 0, sd = 1), #simulate as uniform from copula, threshold later
                            ord = list(mean = 0, sd = 1) #simulate as uniform from copula, threshold later
      )

      # separate storage for binary and ordinal cuts
      if (dist == "ord") {
        levels <- input[[paste0(ns, "_levels")]]
        cuts <- sapply(1:(levels - 1), function(k) input[[paste0(ns, "_cut", k)]])
        ordinal_cuts[[paste0("node_", i)]] <- cuts
      }

      if (dist == "binary") {
        levels <- input[[paste0(ns, "_levels")]]
        cuts <- sapply(1:(levels - 1), function(k) input[[paste0(ns, "_cut", k)]])
        binary_cuts[[paste0("node_", i)]] <- cuts
      }
    }

    all_params(params)  # for copula function
    # separate storage for discrete so can threshold normal dist from copula
    ordinal_cut_store(ordinal_cuts)
    binary_cut_store(binary_cuts)
  })

  # dynamically render arguments for selected models
  output$model_arguments <- renderUI({

    # get the requested models
    req(input$models)

    # apply to each model in the model list helper function
    panels <- lapply(input$models, function(model) {

      args <- model_args[[model]]

      tagList(

        tags$hr(),
        tags$h4(model),
        tags$h5("What arguments do you want to include?"),

        lapply(names(args), function(arg) {

          selectizeInput(inputId = paste0("arg_", model, "_", arg),
                         label = tagList(
                           tags$strong(args[[arg]]$label),
                           tags$br(),
                           tags$small(args[[arg]]$description)
                         ),
                         choices = args[[arg]]$choices,
                         multiple = TRUE
                         )
        })
      )
    })

    tagList(panels)
  })

  # ask for numeric values for performance measures given those selected
  # atm this is only true positives and false positives
  # but allows for extending to other performance measures in future
  output$performance_values <- renderUI({

    req(input$performance_measures)

    lapply(input$performance_measures, function(measure) {

      numericInput(
        inputId = paste0("performance_", measure),
        label = tagList(
          tags$strong(performance_args[[measure]]$label),
          tags$br(),
          tags$small(performance_args[[measure]]$description)
        ),
        value = NULL
      )
    })
  })

  # print summary of input to user
  output$review_text <- renderPrint({

    req(dist_list(),
        all_params(),
        input$models,
        input$min_sample_size,
        input$max_sample_size,
        input$by_sample_size,
        input$desired_power,
        input$performance_measures,
        input$cores,
        input$reps)

    cat("Number of Nodes:", input$num_nodes, "\n\n")

    cat("Partial correlation matrix:\n")
    print(true_pcor())
    cat("\n")

    cat("Distributions:\n")
    for (i in seq_along(dist_list())) {
      dist <- dist_list()[i]
      params <- all_params()[[i]]
      cat("  Node", i, "-", dist, ":", paste(names(params), params, sep = "=", collapse = ", "), "\n")
    }
    cat("\n")

    cat("Estimation Methods Selected:\n")
    print(input$models)
    cat("\n")

    cat("Sample size range to simulate between: \n")
    print(paste0(input$min_sample_size, " to ", input$max_sample_size, " by ", input$by_sample_size))
    cat("\n")

    cat("Desired power: \n")
    print(input$desired_power)
    cat("\n")

    cat("Desired performance measures: \n")
    print(sapply(
      input$performance_measures,
      function(x) input[[paste0("performance_", x)]]
    ))
    cat("\n")

    cat("Number of computer cores to use for simulations: \n")
    print(input$cores)
    cat("\n")

    cat("Number of repetitions for each estimator: \n")
    print(input$reps)

  })

  #-------------------------------#
  #------start simulation---------#
  #-------------------------------#

  # reactive val to store results of sim
  sim_results <- reactiveVal(NULL)


  # code to run when run_sim button clicked
  observeEvent(input$run_sim, {

    # message to user to inform sim running
    showModal(modalDialog(
      title = "Simulating...",
      "Running network simulations. This may take quite some time.
      See R console output for % completion. Click Dismiss at any time,
      it will not end the simulation. When the simulation is complete,
      the R console will display Simulation finished, and figures will
      automatically appear in the section below",

      easyClose = TRUE
    ))

         req(input$num_nodes,
         input$data_distributions,
         true_pcor(),
         input$reps,
         input$cores,
         input$desired_power,
         input$performance_measures,
         input$min_sample_size,
         input$max_sample_size,
         input$by_sample_size,
         input$models,
         dist_list(),
         all_params())

    true_net <- true_pcor()
    reps <- input$reps
    cores <- input$cores

    sample_sizes <- seq(input$min_sample_size, input$max_sample_size, input$by_sample_size)

    models <- input$models

    param_margins <- all_params()
    margins <- trimws(unlist(strsplit(input$data_distributions, ",")))
    ordinal_cuts <- ordinal_cut_store()
    binary_cuts <- binary_cut_store()

    # create a list of all the models to loop through
    model_arguments <- lapply(input$models, function(model) {

      args <- model_args[[model]]

      lapply(names(args), function(arg) {

        value <- input[[paste0("arg_", model, "_", arg)]]
        choices <- args[[arg]]$choices

        if (is.numeric(choices)) {
          value <- as.numeric(value)
        }

        value

      }) |>
        setNames(names(args))
    })

    names(model_arguments) <- input$models

    model_combinations <- lapply(model_arguments, function(x)
      expand.grid(x, stringsAsFactors = FALSE))


    model_configs <- unlist(
      lapply(names(model_combinations), function(model) {

        combinations <- model_combinations[[model]]

        lapply(seq_len(nrow(combinations)), function(i) {

          args <- as.list(combinations[i, ])

          config <- model_config_function(
            model = model,
            args = args,
            margins = margins
          )

          config$model_config <- paste0(model, "_", i)

          config
        })
      }),
      recursive = FALSE
    )

    # assign to global environment for parSim to use
    # not sure if this is a good idea but it works
    assign("true_net", true_net, envir = .GlobalEnv)
    assign("model_configs", model_configs, envir = .GlobalEnv)
    assign("margins", margins, envir = .GlobalEnv)
    assign("param_margins", param_margins, envir = .GlobalEnv)
    assign("cores", cores, envir = .GlobalEnv)
    assign("ordinal_cuts", ordinal_cuts, envir = .GlobalEnv)
    assign("binary_cuts", binary_cuts, envir = .GlobalEnv)
    assign("model_arguments", model_arguments, envir = .GlobalEnv)

    print("Starting simulation...")

    # parSim code to run simulation
    sim <- parSim(

      sample_size = sample_sizes,
      replications = reps,
      nCores = cores,
      export = c("model_configs","true_net","margins", "param_margins",
                 "ordinal_cuts", "binary_cuts"),

      expression = {

        # transform GGM to zero order cors
        cors <- corpcor::pcor2cor(true_net)
        diag(cors) <- 1

        # in vector form for copula package
        cop_params <- cors[lower.tri(cors)]

        # create the Gaussian copula
        cop <- copula::normalCopula(param = cop_params, dim = ncol(true_net), dispstr = "un")

        # simulate from the copula
        u <- copula::rCopula(sample_size, cop)

        # match margin names to quantile function names
        qfuns <- paste0("q", margins)

        ind <- which(qfuns == "qord" | qfuns == "qbinary")
        qfuns[ind] <- "qnorm"

        # generate mixed data
        data <- as.data.frame(mapply(function(qfun, col, params) {
          do.call(qfun, c(list(p = col), params))
        }, qfuns, as.data.frame(u), param_margins))


        colnames(data) <- paste0("V",seq_len(ncol(data)))

        # threshold ordinal variable if present
        if(any(margins == "ord")) {

          ind <- which(margins == "ord")

          for(i in 1:length(ind)) {

            cut_points <- c(-Inf, ordinal_cuts[[i]], Inf)

            data[,ind[i]] <- cut(data[,ind[i]], breaks = cut_points, labels = FALSE)

          }
        }

        # threshold binary variable if present
        if(any(margins == "binary")) {

          ind <- which(margins == "binary")

          for(i in 1:length(ind)) {

            cut_points <- c(-Inf, binary_cuts[[i]], Inf)

            data[,ind[i]] <- cut(data[,ind[i]], breaks = cut_points, labels = FALSE)

          }
        }

        # list to store estimated networks for each repetition
        networks <- list()

        # estimate requested networks and store
        for(i in 1:length(model_configs)) {

          model_configs[[i]]$data <- data
          idx <- which(names(model_configs[[i]]) == "model_config")

          networks[[i]] <- do.call(welfareNet::estimate.network, model_configs[[i]][-idx])

        }

        # list to store results of est to true comparison
        comp <- lapply(seq_along(networks), function(i) {

          result <- welfareNet::compare.sim.networks(
            true_net,
            networks[[i]],
            metric = c(
              "true_positives",
              "false_positives"
            )
          )

          # data frame to return
          data.frame(model_config = model_configs[[i]]$model_config, result)

        })

        comp <- do.call(rbind, comp)

      }
    )

    # assign results to the reactive sim_results object
    sim_results(sim)
    print("Simulation finished...")

  })

  # helper section to make various objects easily accessible later down
  common_sim <- reactive({

    req(sim_results(),
        input$performance_true_positives,
        input$performance_false_positives)

    sim_data <- sim_results()

    sim_data$model_config <- factor(sim_data$model_config, levels = unique(sim_data$model_config))
    split_sim <- split(sim_data, sim_data$model_config)

    true_net <- true_pcor()

    # create model argument labels in format that can be easily printed as subtitle in plots
    model_arguement_labels <- lapply(model_configs, function(args) {

      args <- args[!names(args) %in% c("data", "type", "level", "model_config",
                                       "iter","burnin","nsample","nburn")]

      paste(names(args),
            unlist(args),
            sep = " = ",
            collapse = "\n")
    })


    list(model_configs = levels(sim_data$model_config),
         model_arguments = model_arguement_labels,
         split_sim = split_sim,
         min_sample_size = input$min_sample_size,
         max_sample_size = input$max_sample_size,
         desired_power = input$desired_power,
         true_positives = input$performance_true_positives,
         false_positives = input$performance_false_positives)

  })

  # RESULTS - power curves

  # shared reactive values so can access some objects across plots
  shared <- reactiveValues()

  # true positives power calculation and plots
  output$true_positives_results_plot <- renderPlot(
    {
      cs <- common_sim()

      # calculate power
      power <- lapply(cs$split_sim, function(x) power_fun(df=x,
                                                          measure="true_positives",
                                                          target=cs$true_positives))

      # fit I splines splines to each estimators dataframe
      true_positives_splines <- lapply(power, function(df) {

        as.data.frame(spline_fun(sample_size = df$sample_size,
                                 performance = df$power,
                                 min_sample_size = cs$min_sample_size,
                                 max_sample_size = cs$max_sample_size,
                                 direction = "non_decreasing"))
      })

      # get sample sizes for target performance values
      x_targets <- lapply(true_positives_splines, function(df) {

        get_sample_size(df = df,
                        target = cs$desired_power)
      })

      # stores sample size so can find false positive power from this later
      shared$x_targets <- x_targets

      # power
      y_targets <- rep(cs$desired_power,length(x_targets))

      # plot
      true_positives_plots <- pmap(
        list(power,
             true_positives_splines,
             cs$model_arguments,
             x_targets,
             y_targets),

        function(sim_data, spline_data, subtitle, x_target, y_target) {

          p <- ggplot(sim_data, aes(x = sample_size, y = power)) +
            geom_point() +
            annotate(
              "segment",
              x = 0, xend = x_target,
              y = y_target, yend = y_target,
              color = "red", linetype = "dotted", linewidth = 1
            ) +
            annotate(
              "segment",
              x = x_target, xend = x_target,
              y = 0, yend = y_target,
              color = "red", linetype = "dotted", linewidth = 1
            ) +
            annotate(
              "text",
              x = -Inf, y = 1,
              label = paste0("n = ", x_target),
              hjust = 0,
              color = "red",
              size = 4
            ) +
            geom_line(
              data = spline_data,
              aes(x = x, y = y_pred),
              color = "blue",
              linewidth = 1.2
            ) +
            labs(
              x = "Sample Size",
              y = "Power for true positives target"
            ) +
            scale_x_continuous(n.breaks = 10) +
            coord_cartesian(
              xlim = c(
                cs$min_sample_size,
                cs$max_sample_size + 10
              ),
              ylim = c(0, 1)
            ) +
            theme_classic() +
            theme(
              text = element_text(size = 8)
            )

          # text above the plot
          text <- wrap_elements(
            grid::textGrob(
              subtitle,
              gp = grid::gpar(fontsize = 10),
              just = "centre"
            )
          )
          text / p
        }
      )

      wrap_plots(
        true_positives_plots,
        ncol = ceiling(sqrt(length(true_positives_plots)))
      )
    }
  )

  # section for false positives power plot
  output$false_positives_results_plot <- renderPlot(
    {
      cs <- common_sim()

      # calculate power
      power <- lapply(cs$split_sim, function(x) power_fun(df = x,
                                                          measure = "false_positives",
                                                          target = cs$false_positives))

      # fit scam splines to each estimators dataframe
      false_positives_splines <- lapply(power, function(df) {

        as.data.frame(scam_fun(sample_size = df$sample_size,
                               performance = df$power,
                               max_sample_size = cs$max_sample_size))
      })

      # get sample sizes for target performance values
      x_targets <- shared$x_targets

      # get power for false positive constraint at the sample size derived
      # from true positives
      y_targets <- Map(function(df, target) {

        get_false_positive_power(df = df, target = target)

      }, false_positives_splines, x_targets)

      # plot
      false_positives_plots <- pmap(
        list(power,
             false_positives_splines,
             cs$model_arguments,
             x_targets,
             y_targets),

        function(sim_data, spline_data, subtitle, x_target, y_target) {

          p <- ggplot(sim_data, aes(x = sample_size, y = power)) +
            geom_point() +
            annotate(
              "segment",
              x = 0, xend = x_target,
              y = y_target, yend = y_target,
              color = "red", linetype = "dotted", linewidth = 1
            ) +
            annotate(
              "segment",
              x = x_target, xend = x_target,
              y = 0, yend = y_target,
              color = "red", linetype = "dotted", linewidth = 1
            ) +
            annotate(
              "text",
              x = -Inf, y = 0,
              label = paste0("Power = ", as.character(y_target)),
              hjust = 0,
              color = "red",
              size = 4
            ) +
            geom_line(
              data = spline_data,
              aes(x = x, y = y_pred),
              color = "blue",
              linewidth = 1.2
            ) +
            labs(
              x = "Sample Size",
              y = "Power for false positive constraint"
            ) +
            scale_x_continuous(n.breaks = 10) +
            coord_cartesian(
              xlim = c(
                cs$min_sample_size,
                cs$max_sample_size + 10
              ),
              ylim = c(0, 1)
            ) +
            theme_classic() +
            theme(
              text = element_text(size = 8)
            )

          # Text above the plot
          text <- wrap_elements(
            grid::textGrob(
              subtitle,
              gp = grid::gpar(fontsize = 10),
              just = "centre"
            )
          )
          text / p
        }
      )
      wrap_plots(
        false_positives_plots,
        ncol = ceiling(sqrt(length(false_positives_plots)))
      )
    }
  )

  #-------------------------------------------------#
  #------------- verify selected result ----------- #
  #-------------------------------------------------#

  # verification arguments
  output$verification_arguments <- renderUI({

    req(input$verification_model)

    verification_model <- input$verification_model
    verification_args <- model_args[[verification_model]]

    tagList(
      tags$h5("Select the arguments for this verification_model:"),

      lapply(names(verification_args), function(arg) {

        selectizeInput(
          inputId = paste0("verification_arg_", verification_model, "_", arg),
          label = tagList(
            tags$strong(verification_args[[arg]]$label),
            tags$br(),
            tags$small(verification_args[[arg]]$description)
          ),
          choices = verification_args[[arg]]$choices,
          multiple = FALSE
        )
      })
    )
  })

  verification_model_config <- reactive({

    req(input$verification_model)

    verification_model <- input$verification_model
    verification_args <- model_args[[verification_model]]

    verification_selected_args <- lapply(names(verification_args), function(arg) {
      input[[paste0("verification_arg_", verification_model, "_", arg)]]
    })

    names(verification_selected_args) <- names(verification_args)

    # convert numeric choices back to numeric
    verification_selected_args <- Map(
      function(value, definition) {

        if (is.numeric(definition$choices)) {
          as.numeric(value)
        } else {
          value
        }

      },
      verification_selected_args,
      verification_args
    )

    model_config_function(
      model = verification_model,
      args = verification_selected_args,
      margins = margins
    )
  })


  verification_results <- reactiveVal(NULL)

  # run verification simulation when run button selected
  observeEvent(input$run_verification_sim, {

    showModal(modalDialog(
      title = "Simulating...",
      "Running verification simulation. This may take quite some time.
      See R console output for % completion. Click Dismiss at any time,
      it will not end the simulation. When the simulation is complete,
      the R console will display 'verification simulation finished', and
      text results will automatically appear in the app section below",

      easyClose = TRUE
    ))


    req(verification_model_config(),
        true_pcor(),
        all_params(),
        dist_list(),
        input$verification_sample_size,
        input$verification_reps,
        input$verification_cores,
        input$verification_true_positives,
        input$verification_false_positives)

    print("Starting verification simulation...")

    true_net <- true_pcor()

    verification_sample_size <- input$verification_sample_size
    verification_reps <- input$verification_reps
    verification_cores <- input$verification_cores

    param_margins <- all_params()
    margins <- trimws(
      strsplit(input$data_distributions, ",")[[1]]
    )

    ordinal_cuts <- ordinal_cut_store()
    binary_cuts <- binary_cut_store()

    verification_model_config <- verification_model_config()

    # parSim simulation
    verification_sim <- parSim(

      sample_size = verification_sample_size,
      replications = verification_reps,
      nCores = verification_cores,
      export = c("true_net","margins","param_margins","ordinal_cuts",
                 "binary_cuts","verification_model_config"),

      expression = {

        cors <- corpcor::pcor2cor(true_net)
        diag(cors) <- 1

        cop_params <- cors[lower.tri(cors)]

        cop <- copula::normalCopula(param = cop_params,
                                    dim = ncol(true_net),
                                    dispstr = "un")

        u <- copula::rCopula(sample_size, cop)

        qfuns <- paste0("q", margins)

        ind <- which(qfuns == "qord" | qfuns == "qbinary")
        qfuns[ind] <- "qnorm"

        data <- as.data.frame(
          mapply(
            function(qfun, col, params) {
              do.call(qfun, c(list(p = col), params))
            }, qfuns, as.data.frame(u), param_margins))

        colnames(data) <- paste0("V",seq_len(ncol(data)))

        # threshold ordinal variable if present
        if(any(margins == "ord")) {

          ind <- which(margins == "ord")

          for(i in 1:length(ind)) {

            cut_points <- c(-Inf, ordinal_cuts[[i]], Inf)

            data[,ind[i]] <- cut(data[,ind[i]], breaks = cut_points, labels = FALSE)

          }
        }

        # threshold binary variable if present
        if(any(margins == "binary")) {

          ind <- which(margins == "binary")

          for(i in 1:length(ind)) {

            cut_points <- c(-Inf, binary_cuts[[i]], Inf)

            data[,ind[i]] <- cut(data[,ind[i]], breaks = cut_points, labels = FALSE)

          }
        }

        # estimate network
        verification_model_config$data <- data

        estimated_network <- do.call(welfareNet::estimate.network,
                                     verification_model_config)

        # compare est to true network
        verification_comp <- welfareNet::compare.sim.networks(true = true_net,
                                                              est = estimated_network,
                                                              metric = c("true_positives",
                                                                         "false_positives"))

        return(verification_comp)
      }
    )

    verification_results(verification_sim)

    print("Verification simulation finished.")

  })

  # calculate verification power
  output$verification_power <- renderText({

    req(verification_results(),
        input$verification_true_positives,
        input$verification_false_positives,
        input$verification_reps)

    verification_true_positives_power <- power_fun(df = verification_results(),
                                                   measure = "true_positives",
                                                   target = input$verification_true_positives)

    verification_false_positives_power <- power_fun(df = verification_results(),
                                                    measure = "false_positives",
                                                    target = input$verification_false_positives)

    paste(paste0("Power for ",
                 input$verification_true_positives,
                 " true positives at n = ",
                 input$verification_sample_size,
                 " is ",
                 verification_true_positives_power$power),
          paste0("Power for constraining false positives to at most ",
                 input$verification_false_positives,
                 " at n = ",
                 input$verification_sample_size,
                 " is ",
                 verification_false_positives_power$power),
          sep = "\n")
  })


} # end server


# create shiny
shinyApp(ui = ui, server = server)
