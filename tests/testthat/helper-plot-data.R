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

update_baselines <- function() {
  identical(Sys.getenv("SCWORKFLOW_UPDATE_BASELINES"), "true")
}

# Checks the baseline path. A missing file is an error unless baselines are being
# updated, so a new baseline can be created.
check_baseline_path <- function(baseline, label) {
  if (!is.character(baseline) || length(baseline) != 1L ||
      is.na(baseline) || !nzchar(baseline)) {
    stop("baseline must be a single file path.")
  }
  if (!update_baselines() && !file.exists(baseline)) {
    stop("Missing ", label, " baseline: ", baseline)
  }
}

# Compares the data with its baseline. With SCWORKFLOW_UPDATE_BASELINES=true it
# writes the baseline instead. Update baselines in the CI image with the same
# OPENBLAS_CORETYPE and thread settings as CI, see CONTRIBUTING.md.
expect_baseline_equal <- function(actual, baseline) {
  if (update_baselines()) {
    dir.create(dirname(baseline), recursive = TRUE, showWarnings = FALSE)
    saveRDS(actual, baseline, compress = "xz")
    return(invisible(actual))
  }
  testthat::expect_equal(actual, readRDS(baseline), info = basename(baseline))
  invisible(actual)
}

expect_plot_data <- function(plot, baseline) {
  check_baseline_path(baseline, "plot-data")
  expect_baseline_equal(ggplot_layer_data(plot), baseline)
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
      fields <- lapply(fields, normalize)
      if (inherits(value, "vpList")) {
        fields <- unname(fields)
        keys <- vapply(fields, function(child) paste(serialize(child, NULL, version = 2),
          collapse = ""), character(1))
        fields <- fields[order(keys)]
      }
      return(list(class = class(value), fields = fields))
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
  check_baseline_path(baseline, "composed-plot")
  expect_baseline_equal(composed_plot_data(plot), baseline)
}

plotly_plot_data <- function(plot) {
  if (!inherits(plot, "plotly")) {
    stop("Plotly comparisons require a plotly object.")
  }
  built <- withr::with_seed(20261201L, plotly::plotly_build(plot))
  traces <- lapply(built$x$data, function(trace) {
    trace$uid <- NULL
    trace
  })
  if (!length(traces)) stop("Plotly plot has no traces to compare.")
  list(data = traces, layout = built$x$layout)
}

expect_plotly_plot_data <- function(plot, baseline) {
  check_baseline_path(baseline, "Plotly")
  expect_baseline_equal(plotly_plot_data(plot), baseline)
}

heatmap_plot_data <- function(plot) {
  if (!methods::is(plot, "Heatmap")) {
    stop("Heatmap comparisons require a ComplexHeatmap Heatmap object.")
  }
  withr::local_pdf(file = NULL)
  grob <- withr::with_seed(20261201L, grid::grid.grabExpr(
    ComplexHeatmap::draw(plot, newpage = FALSE), wrap = TRUE, wrap.grobs = TRUE
  ))
  matrix <- plot@matrix
  row.hashes <- vapply(seq_len(nrow(matrix)), function(row.index) {
    digest::digest(matrix[row.index, , drop = FALSE], algo = "sha256", serializeVersion = 2)
  }, character(1))
  names(row.hashes) <- rownames(matrix)
  list(matrix = list(dim = dim(matrix), dimnames = dimnames(matrix), row_sha256 = row.hashes),
    figure_sha256 = digest::digest(composed_plot_data(grob), algo = "sha256", serializeVersion = 2))
}

expect_heatmap_plot_data <- function(plot, baseline) {
  check_baseline_path(baseline, "heatmap")
  expect_baseline_equal(heatmap_plot_data(plot), baseline)
}

# Local-only visual check. Call it after skip_on_ci(), at the end of a test, so
# the skip does not hide the other expectations. The names of the list are the
# snapshot file names, for example list("valid-input.png" = plot).
expect_plot_images <- function(plots, width = 10, height = 10) {
  for (name in names(plots)) {
    path <- file.path(tempdir(), name)
    withr::with_seed(20261201L,
      ggplot2::ggsave(path, plots[[name]], width = width, height = height))
    testthat::expect_snapshot_file(path, name)
  }
}