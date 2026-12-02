test_that("Annotate_Cell_Types run with normal parameters - Mouse TEC Data",
          {
            tec.data <- getParamACT("TEC")
            output <- suppressWarnings(do.call(annotateCellTypes, tec.data))
            
            ggsave(
              "output/TEC_annotateCellTypes.p1.png",
              output$plots$p1,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/TEC_annotateCellTypes.p1.png", "TEC_annotateCellTypes.p1.png")
            ggsave(
              "output/TEC_annotateCellTypes.p2.png",
              output$plots$p2,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/TEC_annotateCellTypes.p2.png", "TEC_annotateCellTypes.p2.png")
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
          })

test_that("Annotate_Cell_Types run with reduction type TSNE - Mouse TEC Data",
          {
            tec.data <- getParamACT("TEC")
            tec.data$reduction.type <-  "tsne"
            output <- suppressWarnings(do.call(annotateCellTypes, tec.data))
            
            ggsave(
              "output/TEC_annotateCellTypes.tsne.p1.png",
              output$plots$p1,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/TEC_annotateCellTypes.tsne.p1.png", "TEC_annotateCellTypes.tsne.p1.png")
            ggsave(
              "output/TEC_annotateCellTypes.tsne.p2.png",
              output$plots$p2,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/TEC_annotateCellTypes.tsne.p2.png", "TEC_annotateCellTypes.tsne.p2.png")
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
          })


test_that("Test Annotate Cell Types with FineTuning - Mouse TEC dataset", {
  tec.data <- getParamACT("TEC")
  tec.data$do.finetuning <- TRUE
  output <- suppressWarnings(do.call(annotateCellTypes, tec.data))
  
  ggsave(
    "output/TEC_annotateCellTypes.fine.p1.png",
    output$plots$p1,
    width = 10,
    height = 10
  )
  expect_snapshot_file("output/TEC_annotateCellTypes.fine.p1.png", "TEC_annotateCellTypes.fine.p1.png")
  ggsave(
    "output/TEC_annotateCellTypes.fine.p2.png",
    output$plots$p2,
    width = 10,
    height = 10
  )
  expect_snapshot_file("output/TEC_annotateCellTypes.fine.p2.png", "TEC_annotateCellTypes.fine.p2.png")
  
  expect_type(output, "list")
  expected.elements = c("object", "plots")
  expect_setequal(names(output), expected.elements)
})


test_that("Annotate_Cell_Types run with normal parameters - Chariou Data", {
  chariou_data <- getParamACT("Chariou")
  output <- suppressWarnings(do.call(annotateCellTypes, chariou_data))
  
  ggsave(
    "output/Chariou_annotateCellTypes.p1.png",
    output$plots$p1,
    width = 10,
    height = 10
  )
  expect_snapshot_file("output/Chariou_annotateCellTypes.p1.png", "Chariou_annotateCellTypes.p1.png")
  ggsave(
    "output/Chariou_annotateCellTypes.p2.png",
    output$plots$p2,
    width = 10,
    height = 10
  )
  expect_snapshot_file("output/Chariou_annotateCellTypes.p2.png", "Chariou_annotateCellTypes.p2.png")
  
  expect_type(output, "list")
  expected.elements = c("object", "plots")
  expect_setequal(names(output), expected.elements)
  
})

test_that("Annotate_Cell_Types run with normal parameters - NSCLC_Single Data",
          {
            NSCLC_Single.data <- getParamACT("NSCLC_Single")
            output <- suppressWarnings(do.call(annotateCellTypes, NSCLC_Single.data))
            
            ggsave(
              "output/NSCLC_Single_annotateCellTypes.p1.png",
              output$plots$p1,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/NSCLC_Single_annotateCellTypes.p1.png", "NSCLC_Single_annotateCellTypes.p1.png")
            ggsave(
              "output/NSCLC_Single_annotateCellTypes.p2.png",
              output$plots$p2,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/NSCLC_Single_annotateCellTypes.p2.png", "NSCLC_Single_annotateCellTypes.p2.png")
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
          })

test_that("Annotate_Cell_Types run with normal parameters - NSCLC-multi Data",
          {
            nsclc.multi.data <- getParamACT("nsclc-multi")
            output <- suppressWarnings(do.call(annotateCellTypes, nsclc.multi.data))
            
            ggsave(
              "output/NSCLCmulti_annotateCellTypes.p1.png",
              output$plots$p1,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/NSCLCmulti_annotateCellTypes.p1.png", "NSCLCmulti_annotateCellTypes.p1.png")
            ggsave(
              "output/NSCLCmulti_annotateCellTypes.p2.png",
              output$plots$p2,
              width = 10,
              height = 10
            )
            expect_snapshot_file("output/NSCLCmulti_annotateCellTypes.p2.png", "NSCLCmulti_annotateCellTypes.p2.png")
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
          })

test_that("Annotate_Cell_Types run with normal parameters - BRCA Data", {
  brca.data <- getParamACT("BRCA")
  output <- suppressWarnings(do.call(annotateCellTypes, brca.data))
  
  ggsave(
    "output/BRCA_annotateCellTypes.p1.png",
    output$plots$p1,
    width = 10,
    height = 10
  )
  expect_snapshot_file("output/BRCA_annotateCellTypes.p1.png", "BRCA_annotateCellTypes.p1.png")
  ggsave(
    "output/BRCA_annotateCellTypes.p2.png",
    output$plots$p2,
    width = 10,
    height = 10
  )
  expect_snapshot_file("output/BRCA_annotateCellTypes.p2.png", "BRCA_annotateCellTypes.p2.png")
  
  expect_type(output, "list")
  expected.elements = c("object", "plots")
  expect_setequal(names(output), expected.elements)
})

test_that("annotation parameters reuse ordered local reference fixtures", {
  references <- list(HPCA = "hpca", BlueprintEncode = "blueprint",
                     MouseRNAseq = "mouse", ImmGen = "immgen")
  reads <- 0L
  helper_environment <- new.env(parent = baseenv())
  helper_environment$test_path <- file.path
  helper_environment$selectCRObject <- identity
  helper_environment$readRDS <- function(path) {
    expect_identical(path, file.path("fixtures", "references",
                                     "celldex-references.rds"))
    reads <<- reads + 1L
    references
  }
  sys.source(test_path("helper-Annotate_Cell_Types.R"),
             envir = helper_environment)

  datasets <- c(TEC = "Mouse", Chariou = "Mouse", NSCLC_Single = "Human",
                "nsclc-multi" = "Human", BRCA = "Human")
  for (dataset in names(datasets)) {
    parameters <- helper_environment$getParamACT(dataset)
    expect_named(parameters, c("object", "species", "use.clusters",
                               "local.celldex"))
    expect_identical(parameters$object, dataset)
    expect_identical(parameters$species, datasets[[dataset]])
    expect_identical(parameters$use.clusters,
                     if (dataset == "NSCLC_Single") NULL else "seurat_clusters")
    expect_identical(parameters$local.celldex, references)
  }
  expect_identical(reads, 1L)
})
