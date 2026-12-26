# Tests for the comparison helpers in helper-plot-data.R. The helpers compare the
# data behind a figure with a saved baseline, so CI does not need image files.

test_that("plot-data comparisons preserve data and detect changed measurements", {
  plot <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
    ggplot2::geom_point()
  baseline <- tempfile(fileext = ".rds")
  saveRDS(ggplot_layer_data(plot), baseline, compress = "xz")
  expect_silent(expect_plot_data(plot, baseline))
  plot$data$y <- plot$data$y + 1
  expect_failure(expect_plot_data(plot, baseline))
})

test_that("baselines are written, not compared, when SCWORKFLOW_UPDATE_BASELINES is true", {
  plot <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
    ggplot2::geom_point()
  baseline <- file.path(tempfile(), "new", "plot.rds")
  expect_error(expect_plot_data(plot, baseline), "Missing plot-data baseline", fixed = TRUE)
  withr::local_envvar(SCWORKFLOW_UPDATE_BASELINES = "true")
  expect_silent(expect_plot_data(plot, baseline))
  expect_identical(readRDS(baseline), ggplot_layer_data(plot))
  plot$data$y <- plot$data$y + 1
  expect_silent(expect_plot_data(plot, baseline))
  expect_identical(readRDS(baseline), ggplot_layer_data(plot))
  expect_error(expect_plot_data(plot, NA_character_), "single file path", fixed = TRUE)
  withr::local_envvar(SCWORKFLOW_UPDATE_BASELINES = "")
  expect_silent(expect_plot_data(plot, baseline))
})

test_that("plot-data comparisons reject missing baselines and detect missing columns", {
  plot <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
    ggplot2::geom_point()
  baseline <- tempfile(fileext = ".rds")
  expect_error(expect_plot_data(plot, baseline), "Missing plot-data baseline", fixed = TRUE)
  data <- ggplot_layer_data(plot)
  data[[1]]$x <- NULL
  saveRDS(data, baseline, compress = "xz")
  expect_failure(expect_plot_data(plot, baseline))
})

test_that("plot-data comparisons validate argument types and empty plots", {
  plot <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
    ggplot2::geom_point()
  expect_error(ggplot_layer_data(data.frame()), "standalone ggplot", fixed = TRUE)
  expect_error(ggplot_layer_data(ggplot2::ggplot()), "no layer data", fixed = TRUE)
  expect_error(expect_plot_data(plot, NA_character_), "single file path", fixed = TRUE)
  expect_error(expect_plot_data(plot, 1), "single file path", fixed = TRUE)
})

test_that("plot-data comparisons reproduce stochastic layers without changing the random seed", {
  plot <- ggplot2::ggplot(data.frame(x = 1:5, y = 1:5), ggplot2::aes(x, y)) +
    ggplot2::geom_jitter()
  withr::with_seed(15, {
    seed <- .Random.seed
    data <- ggplot_layer_data(plot)
    expect_identical(.Random.seed, seed)
    expect_identical(ggplot_layer_data(plot), data)
    baseline <- tempfile(fileext = ".rds")
    saveRDS(data, baseline, compress = "xz")
    expect_silent(expect_plot_data(plot, baseline))
    expect_identical(.Random.seed, seed)
  })
})

test_that("plot-data comparisons preserve named collections of standalone plots", {
  plot <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
    ggplot2::geom_point()
  plots <- list(first = plot, second = plot + ggplot2::geom_line())
  baseline <- tempfile(fileext = ".rds")
  data <- ggplot_layer_data(plots)
  expect_named(data, names(plots))
  expect_length(data[[2]], 2)
  saveRDS(data, baseline, compress = "xz")
  expect_silent(expect_plot_data(plots, baseline))
  plots$second$data$y <- plots$second$data$y + 1
  expect_failure(expect_plot_data(plots, baseline))
  expect_error(ggplot_layer_data(list(plot, data.frame())), "standalone ggplot", fixed = TRUE)
  expect_error(ggplot_layer_data(list()), "standalone ggplot", fixed = TRUE)
})

test_that("composed-plot comparisons detect data, labels, styles, and panel changes", {
  withr::local_pdf(file = NULL)
  input <- data.frame(x = 1:8, y = 2:9)
  scatter <- ggplot2::ggplot(input, ggplot2::aes(x, y)) + ggplot2::geom_point()
  density <- ggplot2::ggplot(input, ggplot2::aes(y)) + ggplot2::geom_density()
  blank <- ggplot2::ggplot() + ggplot2::theme_void()
  arrange <- function(plots, title = "QC Summary") {
    ggpubr::annotate_figure(ggpubr::ggarrange(plotlist = plots, ncol = 3),
      top = ggpubr::text_grob(title))
  }
  baseline <- tempfile(fileext = ".rds")
  figure <- arrange(list(scatter, density, blank))
  saveRDS(composed_plot_data(figure), baseline, compress = "xz")
  expect_silent(expect_composed_plot_data(arrange(list(scatter, density, blank)), baseline))
  changed <- scatter
  changed$data$y[3] <- 30
  expect_failure(expect_composed_plot_data(arrange(list(changed, density, blank)), baseline))
  expect_failure(expect_composed_plot_data(arrange(list(scatter, density, blank), "Changed"), baseline))
  expect_failure(expect_composed_plot_data(
    arrange(list(scatter + ggplot2::geom_point(colour = "red"), density, blank)), baseline))
  expect_failure(expect_composed_plot_data(arrange(list(density, scatter, blank)), baseline))
  expect_failure(expect_composed_plot_data(arrange(list(scatter, density)), baseline))
  expect_failure(expect_composed_plot_data(
    arrange(list(scatter + ggplot2::ylab("Changed axis"), density, blank)), baseline))
})

test_that("composed-plot comparisons preserve geometry and validate baselines", {
  figure <- gridExtra::arrangeGrob(grid::pointsGrob(0.5, 0.5), grid::textGrob("QC"), ncol = 2)
  baseline <- tempfile(fileext = ".rds")
  expect_error(composed_plot_data(data.frame()), "ggplot or grob", fixed = TRUE)
  expect_error(expect_composed_plot_data(figure, NA_character_), "single file path", fixed = TRUE)
  expect_error(expect_composed_plot_data(figure, baseline), "Missing composed-plot baseline", fixed = TRUE)
  data <- composed_plot_data(figure)
  saveRDS(data, baseline, compress = "xz")
  expect_silent(expect_composed_plot_data(figure, baseline))
  figure$widths <- grid::unit(c(2, 1), "null")
  expect_failure(expect_composed_plot_data(figure, baseline))
  data$fields$grobs[[1]]$fields$x <- NULL
  saveRDS(data, baseline, compress = "xz")
  expect_failure(expect_composed_plot_data(
    gridExtra::arrangeGrob(grid::pointsGrob(0.5, 0.5), grid::textGrob("QC"), ncol = 2), baseline))
})

test_that("composed-plot extraction preserves random state and graphics devices", {
  plot <- ggplot2::ggplot(data.frame(x = 1:8, y = 2:9), ggplot2::aes(x, y)) +
    ggplot2::geom_jitter()
  withr::with_seed(15, {
    seed <- .Random.seed
    device <- grDevices::dev.cur()
    data <- composed_plot_data(plot)
    expect_identical(composed_plot_data(plot), data)
    expect_identical(.Random.seed, seed)
    expect_identical(grDevices::dev.cur(), device)
  })
})

test_that("composed-plot comparisons include every patchwork panel", {
  plot <- ggplot2::ggplot(data.frame(x = 1:3, y = 2:4), ggplot2::aes(x, y)) +
    ggplot2::geom_point()
  changed <- plot
  changed$data$y[2] <- 30
  baseline <- tempfile(fileext = ".rds")
  figure <- patchwork::wrap_plots(plot, plot + ggplot2::geom_line())
  saveRDS(composed_plot_data(figure), baseline, compress = "xz")
  expect_silent(expect_composed_plot_data(
    patchwork::wrap_plots(plot, plot + ggplot2::geom_line()), baseline))
  expect_failure(expect_composed_plot_data(
    patchwork::wrap_plots(changed, plot + ggplot2::geom_line()), baseline))
  expect_failure(expect_composed_plot_data(
    patchwork::wrap_plots(plot, changed + ggplot2::geom_line()), baseline))
  expect_failure(expect_composed_plot_data(
    patchwork::wrap_plots(plot + ggplot2::geom_line(), plot), baseline))
})

test_that("Heatmap content comparisons detect values, annotations, ordering, and styles", {
  values <- matrix(as.double(1:12), nrow = 3, dimnames = list(letters[1:3], LETTERS[1:4]))
  make.plot <- function(matrix = values, groups = c("A", "A", "B", "B"),
                        title = "Expression", colours = c("white", "red")) {
    ComplexHeatmap::Heatmap(matrix, name = "Expression", cluster_rows = FALSE,
      cluster_columns = FALSE, column_title = title,
      col = grDevices::colorRampPalette(colours)(12),
      top_annotation = ComplexHeatmap::HeatmapAnnotation(group = groups,
        col = list(group = c(A = "green", B = "gold"))))
  }
  plot <- make.plot()
  baseline <- tempfile(fileext = ".rds")
  expect_error(heatmap_plot_data(list()), "ComplexHeatmap Heatmap object", fixed = TRUE)
  expect_error(expect_heatmap_plot_data(plot, NA_character_), "single file path", fixed = TRUE)
  expect_error(expect_heatmap_plot_data(plot, baseline), "Missing heatmap baseline", fixed = TRUE)
  extracted <- heatmap_plot_data(plot)
  expect_identical(extracted$matrix$dim, dim(values))
  expect_identical(extracted$matrix$dimnames, dimnames(values))
  expect_named(extracted$matrix$row_sha256, rownames(values))
  expect_equal(unname(nchar(extracted$matrix$row_sha256)), rep(64L, nrow(values)))
  expect_lt(length(memCompress(serialize(extracted, NULL), "xz")), 2048)
  saveRDS(extracted, baseline, compress = "xz")
  expect_silent(expect_heatmap_plot_data(make.plot(), baseline))
  changed <- values
  changed[1, 1] <- 40
  expect_failure(expect_heatmap_plot_data(make.plot(matrix = changed), baseline))
  changed <- values
  changed[1, 1] <- changed[1, 1] + 1e-10
  expect_failure(expect_heatmap_plot_data(make.plot(matrix = changed), baseline))
  expect_failure(expect_heatmap_plot_data(make.plot(groups = c("B", "A", "A", "B")), baseline))
  expect_failure(expect_heatmap_plot_data(make.plot(matrix = values[3:1, ]), baseline))
  expect_failure(expect_heatmap_plot_data(make.plot(matrix = values[, 4:1]), baseline))
  expect_failure(expect_heatmap_plot_data(make.plot(title = "Changed"), baseline))
  expect_failure(expect_heatmap_plot_data(make.plot(colours = c("white", "blue")), baseline))
  withr::with_seed(15, {
    seed <- .Random.seed
    device <- grDevices::dev.cur()
    expect_identical(heatmap_plot_data(plot), heatmap_plot_data(plot))
    expect_identical(.Random.seed, seed)
    expect_identical(grDevices::dev.cur(), device)
  })
})
