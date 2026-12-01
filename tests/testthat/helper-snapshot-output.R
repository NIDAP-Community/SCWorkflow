local({
  dir.create("output", showWarnings = FALSE)
  if (!dir.exists("output")) {
    stop("Cannot create the test snapshot output directory: output")
  }
})