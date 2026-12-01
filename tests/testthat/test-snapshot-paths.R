test_that("PNG snapshots compare the files saved by their tests", {
  test_files <- c(
    "test-Annotate_Cell_Types.R",
    "test-Color_by_Gene.R",
    "test-Filter_Seurat_Object_by_Metadata.R"
  )

  for (test_file in test_files) {
    snapshot_count <- 0L
    for (block in parse(test_path(test_file))) {
      expect_identical(block[[1]], as.name("test_that"))
      output_paths <- character()

      for (statement in as.list(block[[3]])[-1L]) {
        if (!is.call(statement)) next

        if (identical(statement[[1]], as.name("ggsave"))) {
          expect_identical(statement[[3]][[2]], quote(output$plots))
          output_paths <- c(output_paths, statement[[2]])
        }

        if (identical(statement[[1]], as.name("expect_snapshot_file"))) {
          snapshot_path <- statement[[2]]
          snapshot_name <- statement[[3]]
          expect_type(snapshot_path, "character")
          expect_match(snapshot_path, "[.]png$")
          expect_true(snapshot_path %in% output_paths)
          expect_identical(basename(snapshot_path), snapshot_name)
          snapshot_count <- snapshot_count + 1L
        }
      }
    }
    expect_gt(snapshot_count, 0L)
  }
})

test_that("snapshot output setup works without an existing output directory", {
  helper <- normalizePath(test_path("helper-snapshot-output.R"), mustWork = TRUE)
  directory <- tempfile("snapshot-output-")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))

  withr::with_dir(directory, {
    expect_false(dir.exists("output"))
    sys.source(helper, envir = new.env(parent = baseenv()))
    expect_true(dir.exists("output"))

    writeLines("preserved", file.path("output", "existing.txt"))
    sys.source(helper, envir = new.env(parent = baseenv()))
    expect_identical(readLines(file.path("output", "existing.txt")),
                     "preserved")
  })
})

test_that("snapshot output setup does not overwrite a conflicting file", {
  helper <- normalizePath(test_path("helper-snapshot-output.R"), mustWork = TRUE)
  directory <- tempfile("snapshot-output-")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))

  withr::with_dir(directory, {
    writeLines("preserved", "output")
    expect_error(
      sys.source(helper, envir = new.env(parent = baseenv())),
      "Cannot create the test snapshot output directory", fixed = TRUE
    )
    expect_identical(readLines("output"), "preserved")
  })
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