# Single-cell QC, doublet identification, and integration

# 01. Per-sample RNA quality control -------------------------------------------

prepare_single_sample <- function(
  object,
  feature_range = c(300, 8000),
  max_mt = 15,
  nfeatures = 5000,
  pca_dims = 1:30,
  cluster_resolution = 0.1
) {
  DefaultAssay(object) <- "RNA"
  object[["percent.mt"]] <- PercentageFeatureSet(
    object, pattern = "^MT-"
  )
  meta <- object@meta.data
  keep <- rownames(meta)[
    is.finite(meta$nFeature_RNA) &
      meta$nFeature_RNA > feature_range[[1]] &
      meta$nFeature_RNA < feature_range[[2]] &
      is.finite(meta$percent.mt) &
      meta$percent.mt < max_mt
  ]
  if (length(keep) < 10L) stop("Too few cells after RNA quality filtering")
  object <- subset(object, cells = keep)

  object <- NormalizeData(object, verbose = FALSE)
  object <- FindVariableFeatures(
    object,
    selection.method = "vst",
    nfeatures = nfeatures,
    verbose = FALSE
  )
  cellcycle <- cc.genes
  s <- base::intersect(cellcycle$s.genes, rownames(object))
  g2m <- base::intersect(cellcycle$g2m.genes, rownames(object))
  if (length(s) < 3L || length(g2m) < 3L) {
    stop("Cell-cycle gene symbols must match the expression reference")
  }
  object <- CellCycleScoring(
    object,
    s.features = s,
    g2m.features = g2m,
    set.ident = FALSE
  )
  object <- ScaleData(
    object,
    features = VariableFeatures(object),
    vars.to.regress = c("S.Score", "G2M.Score"),
    verbose = FALSE
  )
  object <- RunPCA(
    object,
    npcs = max(pca_dims),
    verbose = FALSE
  )
  object <- FindNeighbors(
    object,
    reduction = "pca",
    dims = pca_dims,
    verbose = FALSE
  )
  FindClusters(
    object,
    resolution = cluster_resolution,
    verbose = FALSE
  )
}

# 02. DoubletFinder identification ---------------------------------------------

call_sample_doublets <- function(
  object,
  expected_rate,
  pcs = 1:30,
  pN = 0.25
) {
  DefaultAssay(object) <- "RNA"
  stopifnot("seurat_clusters" %in% colnames(object@meta.data))
  stopifnot(
    length(expected_rate) == 1L,
    is.finite(expected_rate),
    expected_rate > 0,
    expected_rate < 1
  )
  sweep <- paramSweep(object, PCs = pcs, sct = FALSE)
  stats <- summarizeSweep(sweep, GT = FALSE)
  pk <- find.pK(stats)
  best <- suppressWarnings(as.numeric(
    as.character(pk$pK[which.max(pk$BCmetric)])
  ))
  if (!is.finite(best)) stop("DoubletFinder pK selection failed")
  homotypic <- modelHomotypic(object$seurat_clusters)
  expected <- round(expected_rate * ncol(object) * (1 - homotypic))
  if (!is.finite(expected) || expected < 1L ||
      expected >= ncol(object)) {
    stop("Expected doublet count is outside the valid range")
  }

  before <- grep(
    "^DF\\.classifications",
    names(object@meta.data),
    value = TRUE
  )
  called <- doubletFinder(
    object,
    PCs = pcs,
    pN = pN,
    pK = best,
    nExp = expected,
    sct = FALSE
  )
  after <- base::setdiff(
    grep("^DF\\.classifications", names(called@meta.data), value = TRUE),
    before
  )
  if (length(after) != 1L) {
    stop("Unable to identify the current DoubletFinder classification")
  }
  singlets <- colnames(called)[
    as.character(called@meta.data[[after]]) == "Singlet"
  ]
  if (!length(singlets)) stop("DoubletFinder did not retain any singlets")
  subset(called, cells = singlets)
}

# 03. Sample processing and integration ----------------------------------------

# Sample metadata: Sample, File, Expected_doublet_rate.
sample_info <- read.csv("data/scRNA_samples.csv", stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(sample_info$Sample))

objects <- lapply(seq_len(nrow(sample_info)), function(i) {
  object <- readRDS(sample_info$File[i])
  object$orig.ident <- sample_info$Sample[i]
  object <- RenameCells(object, add.cell.id = sample_info$Sample[i])
  object <- prepare_single_sample(object)
  call_sample_doublets(object, expected_rate = sample_info$Expected_doublet_rate[i])
})

combined <- Reduce(function(a, b) merge(a, y = b), objects)
combined <- JoinLayers(combined, assay = "RNA")

OUT <- "outputs/01_preprocessing"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
saveRDS(combined, file.path(OUT, "qc_scRNA.rds"))

# Initial RNA integration
combined <- NormalizeData(combined, assay = "RNA", verbose = FALSE)
combined <- FindVariableFeatures(
  combined,
  assay = "RNA",
  selection.method = "vst",
  nfeatures = 3000,
  verbose = FALSE
)
combined <- ScaleData(combined, assay = "RNA", verbose = FALSE)
combined <- RunPCA(combined, assay = "RNA", npcs = 30, verbose = FALSE)
combined <- RunHarmony(combined, group.by.vars = "orig.ident", verbose = FALSE)
saveRDS(combined, file.path(OUT, "integrated_scRNA.rds"))
