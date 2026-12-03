ggplot_layer_data <- function(plot) {
  if (is.list(plot) && !inherits(plot, "ggplot") && !inherits(plot, "ggarrange") &&
      length(plot) && all(vapply(plot, inherits, logical(1), "ggplot"))) {
    return(lapply(plot, ggplot_layer_data))
  }
  if (!inherits(plot, "ggplot") || inherits(plot, "ggarrange") ||
      any(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomDrawGrob"), logical(1)))) {
    stop("Plot-data comparisons require a standalone ggplot.")
  }
  data <- withr::with_seed(
    20261201L,
    ggplot2::ggplot_build(plot)$data
  )
  if (!length(data) || !any(vapply(data, nrow, integer(1)) > 0L)) {
    stop("Plot has no layer data to compare.")
  }
  data
}

expect_plot_data <- function(plot, baseline) {
  if (!is.character(baseline) || length(baseline) != 1L ||
      is.na(baseline) || !nzchar(baseline)) {
    stop("baseline must be a single file path.")
  }
  if (!file.exists(baseline)) {
    stop("Missing plot-data baseline: ", baseline)
  }
  actual <- ggplot_layer_data(plot)
  testthat::expect_equal(actual, readRDS(baseline), info = basename(baseline))
  invisible(actual)
}