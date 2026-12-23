test_that(
  "Test Filter Seurat Object by Metadata using Downsampled TEC (Mouse) data
   with normal parameters",
  {
    tec.data <- getParamFSOBM("TEC")
    output <- do.call(filterSeuratObjectByMetadata, tec.data)
    
        expect_type(output, "list")
        expected.elements = c("object", "plots")
        expect_setequal(names(output), expected.elements)
        expect_plot_data(output$plots$plot1,
             test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "TEC_fsobm.plot1.rds"))
        expect_plot_data(output$plots$plot2,
             test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "TEC_fsobm.plot2.rds"))
        skip_on_ci()
        ggsave(file.path(tempdir(), "TEC_fsobm.plot1.png"),
          output$plots$plot1,
           width = 10,
           height = 10)
          expect_snapshot_file(file.path(tempdir(), "TEC_fsobm.plot1.png"), "TEC_fsobm.plot1.png")
        ggsave(file.path(tempdir(), "TEC_fsobm.plot2.png"),
          output$plots$plot2,
           width = 10,
           height = 10)
          expect_snapshot_file(file.path(tempdir(), "TEC_fsobm.plot2.png"), "TEC_fsobm.plot2.png")
    
  }
)


test_that("Test Filter Seurat Object by Metadata using Chariou (Mouse) dataset",
          {
            chariou.data <- getParamFSOBM("Chariou")
            output <-
              do.call(filterSeuratObjectByMetadata, chariou.data)
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
            expect_plot_data(output$plots$plot1,
                             test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "Chariou_fsobm.plot1.rds"))
            expect_plot_data(output$plots$plot2,
                             test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "Chariou_fsobm.plot2.rds"))
            skip_on_ci()
            ggsave(
              file.path(tempdir(), "Chariou_fsobm.plot1.png"),
              output$plots$plot1,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "Chariou_fsobm.plot1.png"), "Chariou_fsobm.plot1.png")
            ggsave(
              file.path(tempdir(), "Chariou_fsobm.plot2.png"),
              output$plots$plot2,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "Chariou_fsobm.plot2.png"), "Chariou_fsobm.plot2.png")
            
          })

test_that("Blank sample name column uses all samples", {
  expect_identical(deparse(formals(filterSeuratObjectByMetadata)$samples.to.include), "c(\"\")")
  expect_identical(formals(filterSeuratObjectByMetadata)$sample.name, "")

  chariou.data <- getParamFSOBM("Chariou")
  chariou.data$sample.name <- ""
  chariou.data$samples.to.include <- ""
  output <- do.call(filterSeuratObjectByMetadata, chariou.data)

  expect_type(output, "list")
  expected.elements = c("object", "plots")
  expect_setequal(names(output), expected.elements)
  expect_true(ncol(output$object) > 0)
  expect_plot_data(output$plots$plot1,
                   test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "Chariou_fsobm.allsamples.plot1.rds"))
  expect_plot_data(output$plots$plot2,
                   test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "Chariou_fsobm.allsamples.plot2.rds"))
  skip_on_ci()
  expect_plot_images(list(
    "Chariou_fsobm.allsamples.plot1.png" = output$plots$plot1,
    "Chariou_fsobm.allsamples.plot2.png" = output$plots$plot2
  ))
})

test_that("Dotted metadata category names are matched after normalization", {
  chariou.data <- getParamFSOBM("Chariou")
  chariou.data$sample.name <- ""
  chariou.data$samples.to.include <- c("")
  chariou.data$category.to.filter <- "SCT_snn_res.2.4"
  chariou.data$values.to.filter <- c("0", "1")
  output <- do.call(filterSeuratObjectByMetadata, chariou.data)

  expect_type(output, "list")
  expected.elements = c("object", "plots")
  expect_setequal(names(output), expected.elements)
  expect_true(ncol(output$object) > 0)
  expect_plot_data(output$plots$plot1,
                   test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "Chariou_fsobm.dotted.plot1.rds"))
  expect_plot_data(output$plots$plot2,
                   test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "Chariou_fsobm.dotted.plot2.rds"))
  skip_on_ci()
  expect_plot_images(list(
    "Chariou_fsobm.dotted.plot1.png" = output$plots$plot1,
    "Chariou_fsobm.dotted.plot2.png" = output$plots$plot2
  ))
})

test_that("Invalid metadata category prints available category columns", {
  chariou.data <- getParamFSOBM("Chariou")
  chariou.data$category.to.filter <- "not_a_column"
  err <- tryCatch({
    do.call(filterSeuratObjectByMetadata, chariou.data)
    NULL
  }, error = identity)

  expect_true(inherits(err, "error"))
  expect_match(conditionMessage(err), "Possible category.to.filter values are", fixed = TRUE)
  expect_match(conditionMessage(err), "seurat_clusters", fixed = TRUE)
})

test_that("Invalid categorical filter values print available values", {
  chariou.data <- getParamFSOBM("Chariou")
  chariou.data$values.to.filter <- "not_a_value"
  err <- tryCatch({
    do.call(filterSeuratObjectByMetadata, chariou.data)
    NULL
  }, error = identity)

  expect_true(inherits(err, "error"))
  expect_match(conditionMessage(err), "Possible values.to.filter values are", fixed = TRUE)
  expect_match(conditionMessage(err), "not_a_value", fixed = TRUE)
})



test_that("Test Filter Seurat Object by Metadata using BRCA (Human) dataset",
          {
            brca.data <- getParamFSOBM("BRCA")
            output <-
              do.call(filterSeuratObjectByMetadata, brca.data)
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
            expect_plot_data(output$plots$plot1,
                             test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "BRCA_fsobm.plot1.rds"))
            expect_plot_data(output$plots$plot2,
                             test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "BRCA_fsobm.plot2.rds"))
            skip_on_ci()
            ggsave(
              file.path(tempdir(), "BRCA_fsobm.plot1.png"),
              output$plots$plot1,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "BRCA_fsobm.plot1.png"), "BRCA_fsobm.plot1.png")
            ggsave(
              file.path(tempdir(), "BRCA_fsobm.plot2.png"),
              output$plots$plot2,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "BRCA_fsobm.plot2.png"), "BRCA_fsobm.plot2.png")
            
          })


test_that("Test Filter Seurat Object by Metadata using NSCLCmulti (Human) data",
          {
            nsclc.multi.data <- getParamFSOBM("nsclc-multi")
            output <-
              do.call(filterSeuratObjectByMetadata, nsclc.multi.data)
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
            expect_plot_data(output$plots$plot1,
                             test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "NSCLCmulti_fsobm.plot1.rds"))
            expect_plot_data(output$plots$plot2,
                             test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "NSCLCmulti_fsobm.plot2.rds"))
            skip_on_ci()
            ggsave(
              file.path(tempdir(), "NSCLCmulti_fsobm.plot1.png"),
              output$plots$plot1,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "NSCLCmulti_fsobm.plot1.png"), "NSCLCmulti_fsobm.plot1.png")
            ggsave(
              file.path(tempdir(), "NSCLCmulti_fsobm.plot2.png"),
              output$plots$plot2,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "NSCLCmulti_fsobm.plot2.png"), "NSCLCmulti_fsobm.plot2.png")
            
          })




test_that("Test Filter Seurat Object by Metadata using NSCLC_Single (Human) data",
          {
            NSCLC_Single.data <- getParamFSOBM("NSCLC_Single")
            output <-
              do.call(filterSeuratObjectByMetadata, NSCLC_Single.data)
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
            expect_plot_data(output$plots$plot1,
                             test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "NSCLC_Single_fsobm.plot1.rds"))
            expect_plot_data(output$plots$plot2,
                             test_path("_plot-data", "Filter_Seurat_Object_by_Metadata", "NSCLC_Single_fsobm.plot2.rds"))
            skip_on_ci()
            ggsave(
              file.path(tempdir(), "NSCLC_Single_fsobm.plot1.png"),
              output$plots$plot1,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "NSCLC_Single_fsobm.plot1.png"), "NSCLC_Single_fsobm.plot1.png")
            ggsave(
              file.path(tempdir(), "NSCLC_Single_fsobm.plot2.png"),
              output$plots$plot2,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "NSCLC_Single_fsobm.plot2.png"), "NSCLC_Single_fsobm.plot2.png")
            
          })
