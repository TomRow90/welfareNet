#' Launch the welfareNet simulator app
#'
#' This function launches the welfareNet R shiny app in a web browser.The app implements an adaptation
#' of the Monte Carlo power simulation approach from Constantin et al. (2023) using
#' simulated mixed data. The R Shiny interface allows the approach to be implemented
#' within a user-friendly guided user interface.
#'
#' @references Constantin, M. A., Schuurman, N. K., & Vermunt, J. K. (2023). A General Monte Carlo Method for Sample Size Analysis in the Context of Network Models. Psychological Methods. https://doi.org/10.1037/met0000555
#'
#' @examples
#'
#' # load app in web browser
#' run.simulator.app()
#'
#' @export

run.simulator.app <- function() {

  app.dir <- system.file("shiny-app",
                         package = "welfareNet",
                         mustWork = TRUE)

  shiny::runApp(
    appDir = app.dir,
    launch.browser = TRUE)

}
