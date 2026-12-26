test_that("Annotate_Cell_Types run with normal parameters - Mouse TEC Data",
          {
            tec.data <- getParamACT("TEC")
            output <- suppressWarnings(do.call(annotateCellTypes, tec.data))
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
            expect_plot_data(output$plots$p1,
                             test_path("_plot-data", "Annotate_Cell_Types", "TEC_annotateCellTypes.p1.rds"))
            expect_plot_data(output$plots$p2,
                             test_path("_plot-data", "Annotate_Cell_Types", "TEC_annotateCellTypes.p2.rds"))
            skip_on_ci()
            ggsave(
              file.path(tempdir(), "TEC_annotateCellTypes.p1.png"),
              output$plots$p1,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "TEC_annotateCellTypes.p1.png"), "TEC_annotateCellTypes.p1.png")
            ggsave(
              file.path(tempdir(), "TEC_annotateCellTypes.p2.png"),
              output$plots$p2,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "TEC_annotateCellTypes.p2.png"), "TEC_annotateCellTypes.p2.png")
          })

test_that("Annotate_Cell_Types run with reduction type TSNE - Mouse TEC Data",
          {
            tec.data <- getParamACT("TEC")
            tec.data$reduction.type <-  "tsne"
            output <- suppressWarnings(do.call(annotateCellTypes, tec.data))
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
            expect_plot_data(output$plots$p1,
                             test_path("_plot-data", "Annotate_Cell_Types", "TEC_annotateCellTypes.tsne.p1.rds"))
            expect_plot_data(output$plots$p2,
                             test_path("_plot-data", "Annotate_Cell_Types", "TEC_annotateCellTypes.tsne.p2.rds"))
            skip_on_ci()
            ggsave(
              file.path(tempdir(), "TEC_annotateCellTypes.tsne.p1.png"),
              output$plots$p1,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "TEC_annotateCellTypes.tsne.p1.png"), "TEC_annotateCellTypes.tsne.p1.png")
            ggsave(
              file.path(tempdir(), "TEC_annotateCellTypes.tsne.p2.png"),
              output$plots$p2,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "TEC_annotateCellTypes.tsne.p2.png"), "TEC_annotateCellTypes.tsne.p2.png")
          })


test_that("Test Annotate Cell Types with FineTuning - Mouse TEC dataset", {
  tec.data <- getParamACT("TEC")
  tec.data$do.finetuning <- TRUE
  output <- suppressWarnings(do.call(annotateCellTypes, tec.data))
  
  expect_type(output, "list")
  expected.elements = c("object", "plots")
  expect_setequal(names(output), expected.elements)
  expect_plot_data(output$plots$p1,
                   test_path("_plot-data", "Annotate_Cell_Types", "TEC_annotateCellTypes.fine.p1.rds"))
  expect_plot_data(output$plots$p2,
                   test_path("_plot-data", "Annotate_Cell_Types", "TEC_annotateCellTypes.fine.p2.rds"))
  skip_on_ci()
  ggsave(
    file.path(tempdir(), "TEC_annotateCellTypes.fine.p1.png"),
    output$plots$p1,
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "TEC_annotateCellTypes.fine.p1.png"), "TEC_annotateCellTypes.fine.p1.png")
  ggsave(
    file.path(tempdir(), "TEC_annotateCellTypes.fine.p2.png"),
    output$plots$p2,
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "TEC_annotateCellTypes.fine.p2.png"), "TEC_annotateCellTypes.fine.p2.png")
})


test_that("Annotate_Cell_Types run with normal parameters - Chariou Data", {
  chariou_data <- getParamACT("Chariou")
  output <- suppressWarnings(do.call(annotateCellTypes, chariou_data))
  
  expect_type(output, "list")
  expected.elements = c("object", "plots")
  expect_setequal(names(output), expected.elements)
  expect_plot_data(output$plots$p1,
                   test_path("_plot-data", "Annotate_Cell_Types", "Chariou_annotateCellTypes.p1.rds"))
  expect_plot_data(output$plots$p2,
                   test_path("_plot-data", "Annotate_Cell_Types", "Chariou_annotateCellTypes.p2.rds"))
  skip_on_ci()
  ggsave(
    file.path(tempdir(), "Chariou_annotateCellTypes.p1.png"),
    output$plots$p1,
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "Chariou_annotateCellTypes.p1.png"), "Chariou_annotateCellTypes.p1.png")
  ggsave(
    file.path(tempdir(), "Chariou_annotateCellTypes.p2.png"),
    output$plots$p2,
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "Chariou_annotateCellTypes.p2.png"), "Chariou_annotateCellTypes.p2.png")
  
})

test_that("Annotate_Cell_Types run with normal parameters - NSCLC_Single Data",
          {
            NSCLC_Single.data <- getParamACT("NSCLC_Single")
            output <- suppressWarnings(do.call(annotateCellTypes, NSCLC_Single.data))
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
            expect_plot_data(output$plots$p1,
                             test_path("_plot-data", "Annotate_Cell_Types", "NSCLC_Single_annotateCellTypes.p1.rds"))
            expect_plot_data(output$plots$p2,
                             test_path("_plot-data", "Annotate_Cell_Types", "NSCLC_Single_annotateCellTypes.p2.rds"))
            skip_on_ci()
            ggsave(
              file.path(tempdir(), "NSCLC_Single_annotateCellTypes.p1.png"),
              output$plots$p1,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "NSCLC_Single_annotateCellTypes.p1.png"), "NSCLC_Single_annotateCellTypes.p1.png")
            ggsave(
              file.path(tempdir(), "NSCLC_Single_annotateCellTypes.p2.png"),
              output$plots$p2,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "NSCLC_Single_annotateCellTypes.p2.png"), "NSCLC_Single_annotateCellTypes.p2.png")
          })

test_that("Annotate_Cell_Types run with normal parameters - NSCLC-multi Data",
          {
            nsclc.multi.data <- getParamACT("nsclc-multi")
            output <- suppressWarnings(do.call(annotateCellTypes, nsclc.multi.data))
            
            expect_type(output, "list")
            expected.elements = c("object", "plots")
            expect_setequal(names(output), expected.elements)
            expect_plot_data(output$plots$p1,
                             test_path("_plot-data", "Annotate_Cell_Types", "NSCLCmulti_annotateCellTypes.p1.rds"))
            expect_plot_data(output$plots$p2,
                             test_path("_plot-data", "Annotate_Cell_Types", "NSCLCmulti_annotateCellTypes.p2.rds"))
            skip_on_ci()
            ggsave(
              file.path(tempdir(), "NSCLCmulti_annotateCellTypes.p1.png"),
              output$plots$p1,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "NSCLCmulti_annotateCellTypes.p1.png"), "NSCLCmulti_annotateCellTypes.p1.png")
            ggsave(
              file.path(tempdir(), "NSCLCmulti_annotateCellTypes.p2.png"),
              output$plots$p2,
              width = 10,
              height = 10
            )
            expect_snapshot_file(file.path(tempdir(), "NSCLCmulti_annotateCellTypes.p2.png"), "NSCLCmulti_annotateCellTypes.p2.png")
          })

test_that("Annotate_Cell_Types run with normal parameters - BRCA Data", {
  brca.data <- getParamACT("BRCA")
  output <- suppressWarnings(do.call(annotateCellTypes, brca.data))
  
  expect_type(output, "list")
  expected.elements = c("object", "plots")
  expect_setequal(names(output), expected.elements)
  expect_plot_data(output$plots$p1,
                   test_path("_plot-data", "Annotate_Cell_Types", "BRCA_annotateCellTypes.p1.rds"))
  expect_plot_data(output$plots$p2,
                   test_path("_plot-data", "Annotate_Cell_Types", "BRCA_annotateCellTypes.p2.rds"))
  skip_on_ci()
  ggsave(
    file.path(tempdir(), "BRCA_annotateCellTypes.p1.png"),
    output$plots$p1,
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "BRCA_annotateCellTypes.p1.png"), "BRCA_annotateCellTypes.p1.png")
  ggsave(
    file.path(tempdir(), "BRCA_annotateCellTypes.p2.png"),
    output$plots$p2,
    width = 10,
    height = 10
  )
  expect_snapshot_file(file.path(tempdir(), "BRCA_annotateCellTypes.p2.png"), "BRCA_annotateCellTypes.p2.png")
})

# Checks the test helper getParamACT(), not annotateCellTypes(). With a stand-in
# for the reference file, it confirms that every dataset gets the pinned references
# in the order the function expects, and that the file is read only once.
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

# Purpose: test the path real users run, where annotateCellTypes() downloads its
# reference sets from celldex because no local copies are supplied.
#
# Why it is separate: every test above passes the pinned local references in
# local.celldex, so they never reach the download calls in the function. Those
# calls are untested otherwise, and a celldex change that breaks them would pass.
#
# What it checks: one mouse dataset and one human dataset, so all four reference
# sets are used. It checks structure only. The result has the object and both
# plots, and the four label columns for the species exist and are not all
# missing. It compares no exact labels or values, so a celldex data update does
# not fail it but a change that breaks the function does.
#
# When it runs: locally only. It needs the network and is skipped when the celldex
# server cannot be reached. It is skipped on CI because the data host
# for the mouse reference, mghp.osn.xsede.org, presents a certificate signed by
# NIH's own authority, which the CI image and GitHub runners do not trust. The
# download then fails with "self signed certificate in certificate chain". On a
# machine that trusts that authority, such as an NIH managed laptop, it runs.
test_that("annotateCellTypes runs with live celldex references when none are supplied", {
  skip_on_ci()
  skip_if_offline("experimenthub.bioconductor.org")

  expected.columns <- list(
    Mouse = c("mouseRNAseq_main", "mouseRNAseq", "immgen_main", "immgen"),
    Human = c("HPCA_main", "HPCA", "BP_encode_main", "BP_encode")
  )
  for (dataset in c("TEC", "BRCA")) {
    parameters <- getParamACT(dataset)
    parameters$local.celldex <- NULL
    # Warnings are hidden to keep the output short, but the hub explains a failed
    # download in them, so they are added to the error message.
    warnings.seen <- character()
    output <- withCallingHandlers(
      tryCatch(
        do.call(annotateCellTypes, parameters),
        error = function(error) {
          stop(paste(c(conditionMessage(error), "Warnings before the error:",
                       unique(warnings.seen)), collapse = "\n"), call. = FALSE)
        }
      ),
      warning = function(warning) {
        warnings.seen <<- c(warnings.seen, conditionMessage(warning))
        invokeRestart("muffleWarning")
      }
    )

    expect_setequal(names(output), c("object", "plots"))
    expect_s3_class(output$plots$p1, "ggplot")
    expect_s3_class(output$plots$p2, "ggplot")
    for (column in expected.columns[[parameters$species]]) {
      expect_true(column %in% colnames(output$object@meta.data),
                  info = paste(dataset, column))
      expect_false(all(is.na(output$object@meta.data[[column]])),
                   info = paste(dataset, column))
    }
  }
})
