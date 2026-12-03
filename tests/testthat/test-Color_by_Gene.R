test_that("plot-data comparisons preserve data and detect changed measurements", {
  plot <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
    ggplot2::geom_point()
  baseline <- tempfile(fileext = ".rds")
  saveRDS(ggplot_layer_data(plot), baseline, compress = "xz")
  expect_silent(expect_plot_data(plot, baseline))
  plot$data$y <- plot$data$y + 1
  expect_failure(expect_plot_data(plot, baseline))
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

test_that("Color by Gene using TEC (Mouse) dataset with normal parameters", {
  tec.data <- getParamCBG("TEC")
  output <- do.call(colorByGene, tec.data)
  expect_type(output, "list")
  expected.elements <- c("data", "plots")
  expect_setequal(names(output), expected.elements)
  expect_plot_data(output$plots[[1]],
                   test_path("_plot-data", "Color_by_Gene", "TEC_colbygeneplot_Gapdh.rds"))
  expect_plot_data(output$plots[[2]],
                   test_path("_plot-data", "Color_by_Gene", "TEC_colbygeneplot_Il2ra.rds"))
  skip_on_ci()
  
  ggsave(
    file.path(tempdir(), "TEC_colbygeneplot_Gapdh.png"),
    output$plots[[1]],
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "TEC_colbygeneplot_Gapdh.png"), "TEC_colbygeneplot_Gapdh.png")
  
  ggsave(
    file.path(tempdir(), "TEC_colbygeneplot_Il2ra.png"),
    output$plots[[2]],
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "TEC_colbygeneplot_Il2ra.png"), "TEC_colbygeneplot_Il2ra.png")
})

test_that("Color by Gene using Chariou (Mouse) dataset", {
  chariou.data <- getParamCBG("Chariou")
  output <- do.call(colorByGene, chariou.data)
  expect_type(output, "list")
  expected.elements <- c("data", "plots")
  expect_setequal(names(output), expected.elements)
  expect_plot_data(output$plots[[1]],
                   test_path("_plot-data", "Color_by_Gene", "Chariou_colbygeneplot_Gapdh.rds"))
  skip_on_ci()
  
  ggsave(
    file.path(tempdir(), "Chariou_colbygeneplot_Gapdh.png"),
    output$plots[[1]],
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "Chariou_colbygeneplot_Gapdh.png"), "Chariou_colbygeneplot_Gapdh.png")
})


test_that("Color by Gene using BRCA (Human) dataset", {
  brca.data <- getParamCBG("BRCA")
  output <- do.call(colorByGene, brca.data)
  expect_type(output, "list")
  expected.elements <- c("data", "plots")
  expect_setequal(names(output), expected.elements)
  expect_plot_data(output$plots[[1]],
                   test_path("_plot-data", "Color_by_Gene", "BRCA_colbygeneplot_PARP8.rds"))
  skip_on_ci()
  
  ggsave(
    file.path(tempdir(), "BRCA_colbygeneplot_PARP8.png"),
    output$plots[[1]],
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "BRCA_colbygeneplot_PARP8.png"), "BRCA_colbygeneplot_PARP8.png")
})


test_that("Test Annotate Cell Types using NSCLCmulti (Human) dataset", {
  nsclc.multi.data <- getParamCBG("nsclc-multi")
  output <- do.call(colorByGene, nsclc.multi.data)
  expect_type(output, "list")
  expected.elements <- c("data", "plots")
  expect_setequal(names(output), expected.elements)
  expect_plot_data(output$plots[[1]],
                   test_path("_plot-data", "Color_by_Gene", "NSCLCmulti_colbygeneplot_AMER2.rds"))
  expect_plot_data(output$plots[[2]],
                   test_path("_plot-data", "Color_by_Gene", "NSCLCmulti_colbygeneplot_CD9.rds"))
  expect_plot_data(output$plots[[3]],
                   test_path("_plot-data", "Color_by_Gene", "NSCLCmulti_colbygeneplot_CEBPD.rds"))
  skip_on_ci()
  
  ggsave(
    file.path(tempdir(), "NSCLCmulti_colbygeneplot_AMER2.png"),
    output$plots[[1]],
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "NSCLCmulti_colbygeneplot_AMER2.png"), "NSCLCmulti_colbygeneplot_AMER2.png")

  ggsave(
    file.path(tempdir(), "NSCLCmulti_colbygeneplot_CD9.png"),
    output$plots[[2]],
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "NSCLCmulti_colbygeneplot_CD9.png"), "NSCLCmulti_colbygeneplot_CD9.png")
  
  ggsave(
    file.path(tempdir(), "NSCLCmulti_colbygeneplot_CEBPD.png"),
    output$plots[[3]],
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "NSCLCmulti_colbygeneplot_CEBPD.png"), "NSCLCmulti_colbygeneplot_CEBPD.png")
})



test_that("Test Annotate Cell Types using NSCLC_Single (Human) dataset", {
  NSCLC_Single.data <- getParamCBG("NSCLC_Single")
  output <- do.call(colorByGene, NSCLC_Single.data)
  expect_type(output, "list")
  expected.elements <- c("data", "plots")
  expect_setequal(names(output), expected.elements)
  expect_plot_data(output$plots[[1]],
                   test_path("_plot-data", "Color_by_Gene", "NSCLC_Single_colbygeneplot_MYC.rds"))
  skip_on_ci()
  
  ggsave(
    file.path(tempdir(), "NSCLC_Single_colbygeneplot_MYC.png"),
    output$plots[[1]],
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "NSCLC_Single_colbygeneplot_MYC.png"), "NSCLC_Single_colbygeneplot_MYC.png")
})


test_that("Color by Gene using TEC (Mouse) dataset, TSNE", {
  tec.data <- getParamCBG("TEC")
  tec.data$reduction.type = "tsne"
  
  output <- do.call(colorByGene, tec.data)
  expect_type(output, "list")
  expected.elements <- c("data", "plots")
  expect_setequal(names(output), expected.elements)
  expect_plot_data(output$plots[[1]],
                   test_path("_plot-data", "Color_by_Gene", "TEC_colbygeneplot_Gapdh.tsne.rds"))
  expect_plot_data(output$plots[[2]],
                   test_path("_plot-data", "Color_by_Gene", "TEC_colbygeneplot_Il2ra.tsne.rds"))
  skip_on_ci()
  
  ggsave(
    file.path(tempdir(), "TEC_colbygeneplot_Gapdh.tsne.png"),
    output$plots[[1]],
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "TEC_colbygeneplot_Gapdh.tsne.png"), "TEC_colbygeneplot_Gapdh.tsne.png")
  
  ggsave(
    file.path(tempdir(), "TEC_colbygeneplot_Il2ra.tsne.png"),
    output$plots[[2]],
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "TEC_colbygeneplot_Il2ra.tsne.png"), "TEC_colbygeneplot_Il2ra.tsne.png")
})


test_that("Color by Gene using TEC (Mouse) dataset, Blue color", {
  tec.data <- getParamCBG("TEC")
  tec.data$color <- "blue"
  
  output <- do.call(colorByGene, tec.data)
  expect_type(output, "list")
  expected.elements <- c("data", "plots")
  expect_setequal(names(output), expected.elements)
  expect_plot_data(output$plots[[1]],
                   test_path("_plot-data", "Color_by_Gene", "TEC_colbygeneplot_Gapdh.blue.rds"))
  expect_plot_data(output$plots[[2]],
                   test_path("_plot-data", "Color_by_Gene", "TEC_colbygeneplot_Il2ra.blue.rds"))
  skip_on_ci()
  
  ggsave(
    file.path(tempdir(), "TEC_colbygeneplot_Gapdh.blue.png"),
    output$plots[[1]],
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "TEC_colbygeneplot_Gapdh.blue.png"), "TEC_colbygeneplot_Gapdh.blue.png")
  
  ggsave(
    file.path(tempdir(), "TEC_colbygeneplot_Il2ra.blue.png"),
    output$plots[[2]],
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "TEC_colbygeneplot_Il2ra.blue.png"), "TEC_colbygeneplot_Il2ra.blue.png")
})
