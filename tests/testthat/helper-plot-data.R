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

composed_plot_data <- function(plot) {
  if (!inherits(plot, "ggplot") && !grid::is.grob(plot)) {
    stop("Composed-plot comparisons require a ggplot or grob.")
  }
  withr::local_pdf(file = NULL)
  normalize <- function(value) {
    if (grid::is.unit(value)) {
      return(list(unit = grid::unitType(value), value = as.character(value)))
    }
    if (inherits(value, c("gPath", "vpPath"))) {
      stop("Composed-plot comparisons do not support grob or viewport paths.")
    }
    if (grid::is.grob(value)) {
      fields <- unclass(value)
      if (length(fields$childrenOrder)) {
        order <- match(fields$childrenOrder, names(fields$children))
        if (anyNA(order)) stop("Grob child order contains an unknown child.")
        fields$children <- fields$children[order]
      }
      fields$name <- NULL
      fields$childrenOrder <- NULL
      if (!is.null(fields$grobs)) fields$grobs <- unname(fields$grobs)
      return(list(class = class(value), fields = lapply(fields, normalize)))
    }
    if (inherits(value, "viewport")) {
      fields <- unclass(value)
      fields$name <- NULL
      fields$parent <- NULL
      return(list(class = class(value), fields = lapply(fields, normalize)))
    }
    if (inherits(value, "gList")) {
      return(lapply(unname(unclass(value)), normalize))
    }
    if (is.environment(value) || is.function(value) || isS4(value)) {
      stop("Unsupported composed-plot field: ", paste(class(value), collapse = ", "))
    }
    if (is.expression(value) || is.language(value)) {
      return(list(expression = deparse(value)))
    }
    if (is.list(value)) return(lapply(value, normalize))
    value
  }
  grob <- if (inherits(plot, "ggplot")) {
    withr::with_seed(20261201L, {
      if (inherits(plot, "patchwork")) patchwork::patchworkGrob(plot) else ggplot2::ggplotGrob(plot)
    })
  } else {
    plot
  }
  normalize(grob)
}

expect_composed_plot_data <- function(plot, baseline) {
  if (!is.character(baseline) || length(baseline) != 1L ||
      is.na(baseline) || !nzchar(baseline)) {
    stop("baseline must be a single file path.")
  }
  if (!file.exists(baseline)) {
    stop("Missing composed-plot baseline: ", baseline)
  }
  actual <- composed_plot_data(plot)
  testthat::expect_equal(actual, readRDS(baseline), info = basename(baseline))
  invisible(actual)
}