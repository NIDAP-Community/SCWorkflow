# for R 4.1.3 ON RStudio Workbench
# restart R
# .libPaths(c("/home/homanpj/R/x86_64-pc-linux-gnu-library/4.1",
#                "/opt/R/4.1.3/lib64/R/library",
#                "/rstudio-files/ccbr-data/renv_cache/single-cell-rna-seq-r4/Snapshot-environment_method/renv/library/R-4.1/x86_64-pc-linux-gnu"))
# library(spatstat.core)
# library(Seurat)
# library(scales)
# library(devtools)
# load_all()
# options(testthat_stop_on_failure = TRUE)
# devtools::test_active_file()

# Test 1: Standard parameters - TEC dataset
test_that("compareCellPopulations returns correct structure with TEC data", {
  params <- getParamCCP("TEC")
  result <- do.call(compareCellPopulations, params)
  
  # Check result structure
  expect_type(result, "list")
  expect_named(result, c("plots", "data"))
  expect_named(result$plots, c("Barplot", "Boxplot"))
  
  # Check plot types
  expect_s3_class(result$plots$Barplot, "gg")
  expect_s3_class(result$plots$Boxplot, "gg")
  
  # Check table structure
  expect_true(is.data.frame(result$data))
  expect_true("Clusters" %in% colnames(result$data))
  
  # Snapshot tests for plots and table
  expect_plot_data(result$plots$Barplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "TEC_Standard_Barplot.rds"))
  expect_plot_data(result$plots$Boxplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "TEC_Standard_Boxplot.rds"))
  skip_on_ci()
  expect_snapshot_file(
    .drawCCPFig(result$plots$Barplot),
    "TEC_Standard_Barplot.png"
  )
  expect_snapshot_file(
    .drawCCPFig(result$plots$Boxplot),
    "TEC_Standard_Boxplot.png"
  )
  expect_snapshot_file(
    .saveCCPTable(result$data),
    "TEC_Standard_Table.rds"
  )
})

# Test 2: Standard parameters - Chariou dataset
test_that("compareCellPopulations works with Chariou data", {
  params <- getParamCCP("Chariou")
  result <- do.call(compareCellPopulations, params)

  expect_type(result, "list")
  expect_s3_class(result$plots$Barplot, "gg")
  expect_s3_class(result$plots$Boxplot, "gg")

  expect_plot_data(result$plots$Barplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "Chariou_Standard_Barplot.rds"))
  expect_plot_data(result$plots$Boxplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "Chariou_Standard_Boxplot.rds"))
  skip_on_ci()
  expect_snapshot_file(
    .drawCCPFig(result$plots$Barplot),
    "Chariou_Standard_Barplot.png"
  )
  expect_snapshot_file(
    .drawCCPFig(result$plots$Boxplot),
    "Chariou_Standard_Boxplot.png"
  )
})

# Test 3: Standard parameters - NSCLC_Single dataset with annotated cell types
test_that("compareCellPopulations works with NSCLC_Single annotated cell types", {
  params <- getParamCCP("NSCLC_Single")
  result <- do.call(compareCellPopulations, params)

  expect_type(result, "list")
  expect_s3_class(result$plots$Barplot, "gg")
  expect_s3_class(result$plots$Boxplot, "gg")

  expect_plot_data(result$plots$Barplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "NSCLC_Single_Standard_Barplot.rds"))
  expect_plot_data(result$plots$Boxplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "NSCLC_Single_Standard_Boxplot.rds"))
  skip_on_ci()
  # Note: NSCLC_Single has only one sample, which creates issues with alluvial flow visualization
  # Skip barplot snapshot for single-sample dataset
  expect_snapshot_file(
    .drawCCPFig(result$plots$Boxplot),
    "NSCLC_Single_Standard_Boxplot.png"
  )
})

# Test 4: Standard parameters - NSCLC dataset
test_that("compareCellPopulations works with NSCLC multi data", {
  params <- getParamCCP("NSCLC")
  result <- do.call(compareCellPopulations, params)

  expect_type(result, "list")
  expect_s3_class(result$plots$Barplot, "gg")
  expect_s3_class(result$plots$Boxplot, "gg")

  expect_plot_data(result$plots$Barplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "NSCLC_Standard_Barplot.rds"))
  expect_plot_data(result$plots$Boxplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "NSCLC_Standard_Boxplot.rds"))
  skip_on_ci()
  expect_snapshot_file(
    .drawCCPFig(result$plots$Barplot),
    "NSCLC_Standard_Barplot.png"
  )
  expect_snapshot_file(
    .drawCCPFig(result$plots$Boxplot),
    "NSCLC_Standard_Boxplot.png"
  )
})

# Test 5: Standard parameters - BRCA dataset
test_that("compareCellPopulations works with BRCA data", {
  params <- getParamCCP("BRCA")
  result <- do.call(compareCellPopulations, params)

  expect_type(result, "list")
  expect_s3_class(result$plots$Barplot, "gg")
  expect_s3_class(result$plots$Boxplot, "gg")

  expect_plot_data(result$plots$Barplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "BRCA_Standard_Barplot.rds"))
  expect_plot_data(result$plots$Boxplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "BRCA_Standard_Boxplot.rds"))
  skip_on_ci()
  expect_snapshot_file(
    .drawCCPFig(result$plots$Barplot),
    "BRCA_Standard_Barplot.png"
  )
  expect_snapshot_file(
    .drawCCPFig(result$plots$Boxplot),
    "BRCA_Standard_Boxplot.png"
  )
})

# Test 6: Counts type parameter - TEC dataset
test_that("compareCellPopulations works with Counts type on TEC data", {
  params <- getParamCCP("TEC")
  params$counts.type <- "Counts"

  result <- do.call(compareCellPopulations, params)

  # Check result structure
  expect_type(result, "list")
  expect_s3_class(result$plots$Barplot, "gg")
  expect_s3_class(result$plots$Boxplot, "gg")

  expect_plot_data(result$plots$Barplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "TEC_Counts_Barplot.rds"))
  expect_plot_data(result$plots$Boxplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "TEC_Counts_Boxplot.rds"))
  skip_on_ci()
  expect_snapshot_file(
    .drawCCPFig(result$plots$Barplot),
    "TEC_Counts_Barplot.png"
  )
})

# Test 7: Custom group order - Chariou dataset
test_that("compareCellPopulations handles custom group order on Chariou", {
  params <- getParamCCP("Chariou")
  params$group.order <- c("1", "0")  # Status levels

  result <- do.call(compareCellPopulations, params)

  expect_type(result, "list")
  expect_s3_class(result$plots$Barplot, "gg")

  expect_plot_data(result$plots$Barplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "Chariou_CustomOrder_Barplot.rds"))
  expect_plot_data(result$plots$Boxplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "Chariou_CustomOrder_Boxplot.rds"))
  skip_on_ci()
  expect_snapshot_file(
    .drawCCPFig(result$plots$Barplot),
    "Chariou_CustomOrder_Barplot.png"
  )
})

# Test 8: Custom wrap columns - NSCLC_Single dataset
test_that("compareCellPopulations handles custom wrap.ncols on NSCLC_Single", {
  params <- getParamCCP("NSCLC_Single")
  params$wrap.ncols <- 3  # Change from default 5 to 3 columns

  result <- do.call(compareCellPopulations, params)

  expect_type(result, "list")
  expect_s3_class(result$plots$Barplot, "gg")
  expect_s3_class(result$plots$Boxplot, "gg")

  expect_plot_data(result$plots$Barplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "NSCLC_Single_CustomWrap_Barplot.rds"))
  expect_plot_data(result$plots$Boxplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "NSCLC_Single_CustomWrap_Boxplot.rds"))
  skip_on_ci()
  expect_snapshot_file(
    .drawCCPFig(result$plots$Boxplot),
    "NSCLC_Single_CustomWrap_Boxplot.png"
  )
})

# Test 9: Input validation - non-Seurat object
test_that("compareCellPopulations validates input object", {
  expect_error(
    compareCellPopulations(
      object = list(),
      annotation.column = "cell_type",
      group.column = "treatment"
    ),
    "must be a Seurat object"
  )
})

# Test 10: Missing column validation - TEC dataset
test_that("compareCellPopulations validates metadata columns on TEC", {
  params <- getParamCCP("TEC")
  params$annotation.column <- "nonexistent_column"

  expect_error(
    do.call(compareCellPopulations, params),
    "missing from metadata"
  )
})

# Test 11: Invalid counts.type parameter
test_that("compareCellPopulations validates counts.type parameter", {
  params <- getParamCCP("TEC")
  params$counts.type <- "Invalid"

  expect_error(
    do.call(compareCellPopulations, params),
    "must be either 'Frequency' or 'Counts'"
  )
})

# Test 12: Table output validation - BRCA dataset
test_that("compareCellPopulations table contains expected columns on BRCA", {
  params <- getParamCCP("BRCA")
  result <- do.call(compareCellPopulations, params)

  # Check for _CellCounts and _Percent suffixed columns
  expect_true(any(grepl("_CellCounts$", colnames(result$data))))
  expect_true(any(grepl("_Percent$", colnames(result$data))))
  expect_plot_data(result$plots$Barplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "BRCA_Table_Barplot.rds"))
  expect_plot_data(result$plots$Boxplot,
                   test_path("_plot-data", "Compare_Cell_Populations", "BRCA_Table_Boxplot.rds"))
})

