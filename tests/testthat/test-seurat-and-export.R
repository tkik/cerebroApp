test_that("cerebroApp functions work with modern Seurat (Assay5) and GSVA", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("SeuratObject")

  pbmc <- readRDS(system.file("extdata/v1.3/pbmc_seurat.rds", package = "cerebroApp"))
  pbmc <- Seurat::UpdateSeuratObject(pbmc)
  counts <- SeuratObject::LayerData(pbmc, assay = "RNA", layer = "counts")

  pbmc5 <- Seurat::CreateSeuratObject(counts = counts, meta.data = pbmc@meta.data)
  pbmc5 <- Seurat::NormalizeData(pbmc5, verbose = FALSE)
  pbmc5 <- Seurat::FindVariableFeatures(pbmc5, verbose = FALSE)
  pbmc5 <- Seurat::ScaleData(pbmc5, verbose = FALSE)
  pbmc5 <- Seurat::RunPCA(pbmc5, npcs = 5, verbose = FALSE)
  pbmc5 <- Seurat::RunUMAP(pbmc5, dims = 1:5, verbose = FALSE)

  pbmc5 <- addPercentMtRibo(pbmc5, organism = "hg", gene_nomenclature = "name")
  expect_true("percent_mt" %in% colnames(pbmc5@meta.data))
  expect_true("percent_ribo" %in% colnames(pbmc5@meta.data))

  pct <- calculatePercentGenes(pbmc5, genes = list(example = c("FTL", "FTH1")))
  expect_length(pct$example, ncol(pbmc5))

  pbmc5 <- getMostExpressedGenes(pbmc5, groups = c("sample", "seurat_clusters"))
  expect_true("sample" %in% names(pbmc5@misc$most_expressed_genes))

  pbmc5 <- getMarkerGenes(
    pbmc5,
    groups = c("sample", "seurat_clusters"),
    assay = "RNA",
    organism = "none",
    verbose = FALSE
  )
  expect_true("cerebro_seurat" %in% names(pbmc5@misc$marker_genes))

  gmt <- system.file("extdata/example_gene_set.gmt", package = "cerebroApp")
  pbmc5 <- performGeneSetEnrichmentAnalysis(
    pbmc5,
    GMT_file = gmt,
    groups = c("sample", "seurat_clusters")
  )
  expect_true("cerebro_GSVA" %in% names(pbmc5@misc$enriched_pathways))

  out_crb <- tempfile(fileext = ".crb")
  exportFromSeurat(
    pbmc5,
    file = out_crb,
    experiment_name = "test_seurat5",
    organism = "hg",
    groups = c("sample", "seurat_clusters"),
    nUMI = "nCount_RNA",
    nGene = "nFeature_RNA",
    verbose = FALSE
  )
  expect_true(file.exists(out_crb))

  crb <- readRDS(out_crb)
  expect_s3_class(crb, "Cerebro_v1.3")
  expect_equal(ncol(crb$getExpressionMatrix()), ncol(pbmc5))
})

test_that("exportFromSCE works with SingleCellExperiment", {
  skip_if_not_installed("SingleCellExperiment")

  sce <- readRDS(system.file("extdata/v1.3/pbmc_SCE.rds", package = "cerebroApp"))
  out_crb <- tempfile(fileext = ".crb")
  exportFromSCE(
    sce,
    file = out_crb,
    experiment_name = "test_sce",
    organism = "hg",
    groups = c("sample", "cluster"),
    verbose = FALSE
  )
  expect_true(file.exists(out_crb))
  crb <- readRDS(out_crb)
  expect_s3_class(crb, "Cerebro_v1.3")
})
