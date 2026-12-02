
for (data in c('TEC','Chariou','NSCLC_Multi','NSCLC_Single')) {
  
  
  
  testRawDataIsolated(paste0("Test Filter and QC - Standard (",data," dataset)"), {
    
    
    data.run <- getParamRaw(data)
    if(any(file.exists(data.run$input)==F)){next}
    cell.cycle.genes <- Seurat::cc.genes
    Raw.out <- do.call(processRawData, data.run)
    
    # saveRDS(Raw.out$object, 
    #         test_path(paste0("fixtures/",data,"/",data,"_Filtered_SO_downsample.rds")))
    
    
    # create output
    expected.elements = c("object","plots")
    expect_setequal(names(Raw.out), expected.elements)
    # SO contains object same length as input
    expect_equal(length(Raw.out$object),length(grep('.csv',data.run$input,
                                                    invert = T,value = T)))
    # figure slot is a ggplot
    expect_equal(class(Raw.out$plots[[1]])[2], 'ggplot')
    # SO slot contains data
    expect_true(object.size(Raw.out$object[[1]]@assays$RNA@counts) > 0)
    # plot slot contains data
    expect_true(object.size(Raw.out$plots) > 0)

    expect_identical(Seurat::cc.genes, cell.cycle.genes)
    if (data.run$organism == "Mouse") {
      cell.cycle.genes <- lapply(cell.cycle.genes, stringr::str_to_title)
    }
    score.columns <- c("S.Score", "G2M.Score", "CC.Difference")
    for (sample.name in names(Raw.out$object)) {
      object <- Raw.out$object[[sample.name]]
      expected <- Seurat::CellCycleScoring(
        object = object,
        g2m.features = cell.cycle.genes$g2m.genes,
        s.features = cell.cycle.genes$s.genes
      )
      expected$CC.Difference <- expected$S.Score - expected$G2M.Score
      expect_equal(object@meta.data[, score.columns],
                   expected@meta.data[, score.columns])
    }
    
    # Check for Identical files
    skip_on_ci()
    expect_snapshot_file(
      .drawFig(Raw.out$plots$CombinedQC),
      paste0(data,"_Standard_combFig.png")
    )
    # expect_snapshot_file( # Test failed each run with no changes
    #   .saveSO(Raw.out$object),
    #   paste0(data,"_Standard.rds")
    # )
    
    
  })
  
}

for (data in c('BRCA')) {

  testRawDataIsolated(paste0("Test Split h5 (",data," dataset)"), {


    data.run <- getParamRaw(data)
    if(any(file.exists(data.run$input)==F)){next}
    
    Raw.out <- do.call(processRawData, data.run)

    # create output
    expected.elements = c("object","plots")
    expect_setequal(names(Raw.out), expected.elements)
    # SO is Split into multiple files
    expect_false(isTRUE(all.equal(length(Raw.out$object),
                                  length(data.run$input))))
    # figure slot is a ggplot
    expect_equal(class(Raw.out$plots[[1]])[2], 'ggplot')
    # SO slot contains data
    expect_true(object.size(Raw.out$object[[1]]@assays$RNA@counts) > 0)
    # plot slot contains data
    expect_true(object.size(Raw.out$plots) > 0)

    # Check for Identical files
    skip_on_ci()
    expect_snapshot_file(
      .drawFig(Raw.out$plots$CombinedQC),
      paste0(data,"_Standard_combFig.png")
    )
    # expect_snapshot_file( # Test failed each run with no changes
    #   .saveSO(Raw.out$object),
    #   paste0(data,"_Standard.rds")
    # )

  })

}

for (data in c('Chariou')) {

  testRawDataIsolated(paste0("Blank rename column does not rename metadata-backed samples (",data," dataset)"), {


    data.run <- getParamRaw(data)
    if(any(file.exists(data.run$input)==F)){next}
    data.run$rename.col <- ""

    Raw.out <- do.call(processRawData, data.run)
    meta.table <- read.delim(data.run$sample.metadata.table, header = T, sep = '\t')

    expect_setequal(names(Raw.out$object), meta.table[[data.run$sample.name.column]])
    expect_false(any(names(Raw.out$object) %in% meta.table$Rename))
    expect_true("Rename" %in% colnames(Raw.out$object[[1]]@meta.data))

  })

}

for (data in c('BRCA')) {

  testRawDataIsolated(paste0("Metadata sample count mismatch points to split h5 parameter (",data," dataset)"), {


    data.run <- getParamRaw(data)
    if(any(file.exists(data.run$input)==F)){next}
    data.run$split.h5 <- F

    expect_error(
      do.call(processRawData, data.run),
      "If an .h5 file contains multiple samples, check the split.h5 parameter and set it to TRUE",
      fixed = TRUE
    )

  })

}

for (data in c('BRCA')) {

  testRawDataIsolated(paste0("Metadata sample count mismatch points to split h5 parameter when sample column is blank (",data," dataset)"), {


    data.run <- getParamRaw(data)
    if(any(file.exists(data.run$input)==F)){next}
    data.run$split.h5 <- F
    data.run$sample.name.column <- ""

    expect_error(
      do.call(processRawData, data.run),
      "If an .h5 file contains multiple samples, check the split.h5 parameter and set it to TRUE",
      fixed = TRUE
    )

  })

}


################################################################
################################################################

for (data in c('Chariou')) {
  
  testRawDataIsolated(paste0("Test Filter and QC - TCR data for (",data," dataset)"), {
    
    
    data.run <- getParamRaw(data)
    if(any(file.exists(data.run$input)==F)){next}
    
    Raw.out <- do.call(processRawData, data.run)
    
    # create output
    expected.elements = c("object","plots")
    expect_setequal(names(Raw.out), expected.elements)
    # SO contains object same length as input
    expect_equal(length(Raw.out$object),length(grep('.csv',data.run$input,
                                                    invert = T,value = T)))
    # figure slot is a ggplot
    expect_equal(class(Raw.out$plots[[1]])[2], 'ggplot')
    # SO slot contains data
    expect_true(object.size(Raw.out$object[[1]]@assays$RNA@counts) > 0)
    # plot slot contains data
    expect_true(object.size(Raw.out$plots) > 0)
    
    TCRmeta=c("ab_pair","cell_beta_seq_list","cell_beta_reads_list",
              "cell_unique_betas","cell_TRBV_list",
              "cell_TRBJ_list","cell_alpha_seq_list","cell_alpha_reads_list",
              "cell_unique_alphas", "isPolyAlphaCell",
              "isPolyBetaCell","cell_top_beta","cell_TRBV",
              "cell_TRBJ","cell_top_alpha",
              "cell_TRAV","cell_TRAJ","clonotype_id",
              "summarized_cell_top_alpha", "summarized_cell_top_beta",
              "summarized_clonotype_id")
    for (n in names(Raw.out$object)) {
      so=Raw.out$object[[n]]
      # check if TCR metadata columns have been added
      expect_true(all(TCRmeta%in%colnames(so@meta.data)),
                  label = paste0("Sample: ",n,
                                 " Metadata table not updated with TCR data"))
      # Check if TCR Metadata Columns contain data
      
      TCRtbl=so@meta.data[!is.na(so@meta.data[,TCRmeta[1]]),TCRmeta,drop=F]
      # Check if TCR data is added 
      expect_gt(nrow(TCRtbl),0,
                label = paste0("Sample: ",n, " TCR data Not Added"))
      # Check if TCR data is added 
      expect_equal(nrow(TCRtbl[rowSums(is.na(TCRtbl))>0,]),0 ,
                   label = paste0("Sample: ",n,
                                  " TCR data contains missing values"))
      
    }
    
    # Check for Identical files
    skip_on_ci()
    expect_snapshot_file(
      .drawFig(Raw.out$plots$CombinedQC),
      paste0(data,"_TCR_combFig.png")
    )
    # expect_snapshot_file( # Test failed each run with no changes
    #   .saveSO(Raw.out$object),
    #   paste0(data,"_Standard.rds")
    # )
    
  })
  
}



################################################################

for (data in c('TEC')) {
  
  testRawDataIsolated(paste0("Test Filter and QC - Regex (",data," dataset)"), {
    
    data.run <- getParamRaw(data)
    data.run$keep = TRUE
    data.run$file.filter.regex = "1|2"
    Raw.out <- do.call(processRawData, data.run)
    
    
    # create output
    expected.elements = c("object","plots")
    expect_setequal(names(Raw.out), expected.elements)
    # SO contains object same length as input
    expect_equal(length(Raw.out$object),2)
    # test that samples 
    
    # figure slot is a ggplot
    expect_equal(class(Raw.out$plots[[1]])[2], 'ggplot')
    # SO slot contains data
    expect_true(object.size(Raw.out$object[[1]]@assays$RNA@counts) > 0)
    # plot slot contains data
    expect_true(object.size(Raw.out$plots) > 0)
    
    # Check for Identical files
    skip_on_ci()
    expect_snapshot_file(
      .drawFig(Raw.out$plots$CombinedQC),
      paste0(data,"_Regex_combFig.png")
    )
    # expect_snapshot_file( # Test failed each run with no changes
    #   .saveSO(Raw.out$object),
    #   paste0(data,"_Standard.rds")
    # )
    
    
  })
  
}


################################################################

# for (data in c('TEC')) {
#   
#   test_that(paste0("Test Filter and QC - Test organsim ERROR:  (",data," dataset)"), {
#     
#     data.run <- getParamRaw(data)
#     data.run$organism = "Human"
#     Raw.out <- do.call(processRawData, data.run)
#     
#     expect_error(do.call(processRawData, data.run), 
#           c("No Mitochondrial Genes Detected: Wrong Organism may be selected.
#            Supported Organisms are Human or Mouse"), ignore.case = TRUE)
#     
#   })
#   
# }
