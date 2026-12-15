test_that(
  "Test Filter Seurat Object by Metadata using Downsampled TEC (Mouse) data
   with normal parameters",
  {
    tec.data <- getParamFSOBM("TEC")
    output <- do.call(filterSeuratObjectByMetadata, tec.data)
    
    ggsave("output/TEC_fsobm.plot1.png",
          output$plots$plot1,
           width = 10,
           height = 10)
            expect_snapshot_file("output/TEC_fsobm.plot1.png", "TEC_fsobm.plot1.png")
    ggsave("output/TEC_fsobm.plot2.png",
          output$plots$plot2,
           width = 10,
           height = 10)
            expect_snapshot_file("output/TEC_fsobm.plot2.png", "TEC_fsobm.plot2.png")
    
    expect_type(output, "list")
    expected.elements = c("object", "plots")
    expect_setequal(names(output), expected.elements)
    
  }
)


test_that("Test Filter Seurat Object by Metadata using Chariou (Mouse) dataset",
          {
            chariou.data <- getParamFSOBM("Chariou")
            output <-
              do.call(filterSeuratObjectByMetadata, chariou.data)
            
            ggsave(
              "output/Chariou_fsobm.plot1.png",
              output$plots$plot1,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/Chariou_fsobm.plot1.png", "Chariou_fsobm.plot1.png")
            ggsave(
              "output/Chariou_fsobm.plot2.png",
              output$plots$plot2,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/Chariou_fsobm.plot2.png", "Chariou_fsobm.plot2.png")
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
            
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
            
            ggsave(
              "output/BRCA_fsobm.plot1.png",
              output$plots$plot1,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/BRCA_fsobm.plot1.png", "BRCA_fsobm.plot1.png")
            ggsave(
              "output/BRCA_fsobm.plot2.png",
              output$plots$plot2,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/BRCA_fsobm.plot2.png", "BRCA_fsobm.plot2.png")
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
            
          })


test_that("Test Filter Seurat Object by Metadata using NSCLCmulti (Human) data",
          {
            nsclc.multi.data <- getParamFSOBM("nsclc-multi")
            output <-
              do.call(filterSeuratObjectByMetadata, nsclc.multi.data)
            
            ggsave(
              "output/NSCLCmulti_fsobm.plot1.png",
              output$plots$plot1,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/NSCLCmulti_fsobm.plot1.png", "NSCLCmulti_fsobm.plot1.png")
            ggsave(
              "output/NSCLCmulti_fsobm.plot2.png",
              output$plots$plot2,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/NSCLCmulti_fsobm.plot2.png", "NSCLCmulti_fsobm.plot2.png")
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
            
          })




test_that("Test Filter Seurat Object by Metadata using NSCLC_Single (Human) data",
          {
            NSCLC_Single.data <- getParamFSOBM("NSCLC_Single")
            output <-
              do.call(filterSeuratObjectByMetadata, NSCLC_Single.data)
            
            ggsave(
              "output/NSCLC_Single_fsobm.plot1.png",
              output$plots$plot1,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/NSCLC_Single_fsobm.plot1.png", "NSCLC_Single_fsobm.plot1.png")
            ggsave(
              "output/NSCLC_Single_fsobm.plot2.png",
              output$plots$plot2,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/NSCLC_Single_fsobm.plot2.png", "NSCLC_Single_fsobm.plot2.png")
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
            
          })
