#This helper script will return parameters for each test dependent on the input:

# annotateCellTypes() downloads its celldex reference sets unless local copies
# are passed in local.celldex. Downloads need the network and depend on what
# celldex serves, so CI runners and offline machines could not run these tests
# reliably. The four references are now a pinned fixture from the test-fixtures
# release, and the order matters because the function picks them by position.
# The file is read once and reused by every test.
getACTReferences <- local({
    references <- NULL
    function() {
        if (is.null(references)) {
            references <<- readRDS(test_path("fixtures", "references",
                                                                         "celldex-references.rds"))
        }
        references
    }
})

getParamACT <- function(data){

  if(data == "TEC"){
      object <- selectCRObject("TEC")
      species <- "Mouse"
      use.clusters = "seurat_clusters"
  } else if (data == "Chariou") {
      object <- selectCRObject("Chariou")
      species <- "Mouse"
      use.clusters = "seurat_clusters"
  } else if (data == "NSCLC_Single") {
      object <- selectCRObject("NSCLC_Single")
      species <- "Human"
      use.clusters <- NULL
  } else if (data == "nsclc-multi") {
      object <- selectCRObject("nsclc-multi")
      species <- "Human"
      use.clusters = "seurat_clusters"
  } else if (data == "BRCA") {
      object <- selectCRObject("BRCA")
      species <- "Human"
      use.clusters = "seurat_clusters"
  }
 
    return(list("object" = object, "species" = species,
                            "use.clusters" = use.clusters,
                            "local.celldex" = getACTReferences()))
}
