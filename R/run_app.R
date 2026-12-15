#' Launch the iPEB Shiny explorer
#'
#' Opens the Shiny app that ships with the package. In the app you can load
#' the built-in example or upload a long-format CSV file. You can then choose
#' the objective, the sensitivity floor, the specificity, the detection windows
#' for fitting and for evaluation, the layer options and feature selection.
#' The app fits \code{\link{ipeb}} and shows the marker weights and the
#' evaluation on held-out subjects.
#'
#' The app needs the \pkg{shiny} package. Install it with
#' \code{install.packages("shiny")}. A hosted version that runs in the browser
#' is linked from the package README.
#'
#' @param ... Additional arguments passed to \code{\link[shiny]{runApp}}, for
#'   example \code{launch.browser} or \code{port}.
#'
#' @return \code{NULL}, invisibly. The function is called to launch the app.
#'
#' @examples
#' if (interactive()) {
#'   run_app()
#' }
#'
#' @seealso \code{\link{ipeb}}
#' @export
run_app <- function(...) {
  if (!requireNamespace("shiny", quietly = TRUE)) {
    stop("The 'shiny' package is required to run the app. ",
         "Install it with install.packages(\"shiny\").", call. = FALSE)
  }
  app_dir <- system.file("shiny-app", package = "iPEB")
  if (app_dir == "" || !file.exists(file.path(app_dir, "app.R"))) {
    stop("Could not find the Shiny app. Try reinstalling iPEB.",
         call. = FALSE)
  }
  shiny::runApp(app_dir, ...)
  invisible(NULL)
}
