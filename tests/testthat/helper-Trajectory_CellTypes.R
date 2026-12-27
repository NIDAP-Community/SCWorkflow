captureTrajectoryPlots <- function(trajectory) {
  captured.plots <- list()
  capture.plot <- function(plot, ...) {
    if (inherits(plot, "ggplot")) {
      captured.plots[[length(captured.plots) + 1L]] <<- plot
      return(invisible(plot))
    }
    base::print(plot, ...)
  }
  environment(trajectory) <- list2env(list(
    print = capture.plot,
    plot = function(plot, ...) {
      if (inherits(plot, "ggplot")) return(capture.plot(plot, ...))
      graphics::plot(plot, ...)
    }
  ), parent = environment(trajectory))
  list(run = trajectory, plots = function() captured.plots)
}