# Major-cell clustering and annotation

# 01. Setup --------------------------------------------------------------------

IN <- "data/integrated_scRNA.rds"
object <- readRDS(IN)

OUT <- "outputs/02_major_cell_annotation"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# 02. Data preprocessing -------------------------------------------------------

# 02.1 Data normalization
DefaultAssay(object) <- "RNA"

object <- NormalizeData(
  object,
  assay = "RNA",
  verbose = FALSE
)

object <- FindVariableFeatures(
  object,
  selection.method = "vst",
  nfeatures = 3000,
  verbose = FALSE
)

object <- ScaleData(
  object,
  features = VariableFeatures(object),
  vars.to.regress = c("percent.mt", "S.Score", "G2M.Score"),
  verbose = FALSE
)

# 02.2 PCA
object <- RunPCA(
  object,
  npcs = 50,
  verbose = FALSE
)

ElbowPlot(object, ndims = 50)

# 02.3 Harmony
object <- RunHarmony(
  object,
  group.by.vars = "orig.ident",
  nclust = 100,
  theta = 1,
  lambda = 1,
  max_iter = 30,
  .options = harmony_options(
    block.size = 0.01,
    max.iter.cluster = 1000,
    epsilon.harmony = 1e-5,
    epsilon.cluster = 1e-5
  ),
  verbose = FALSE
)

# 02.4 Graph construction and resolution assessment
object <- FindNeighbors(
  object,
  reduction = "harmony",
  dims = 1:30,
  verbose = FALSE
)

object <- FindClusters(
  object,
  graph.name = "RNA_snn",
  resolution = c(0.05, 0.1, 0.2, 0.3, 0.5),
  verbose = FALSE
)

clustree(
  object@meta.data,
  prefix = "RNA_snn_res."
)

# 02.5 Final clustering
object <- FindClusters(
  object,
  graph.name = "RNA_snn",
  resolution = 0.1,
  verbose = FALSE
)

# 02.6 UMAP
object <- RunUMAP(
  object,
  reduction = "harmony",
  dims = 1:30,
  n.neighbors = 30,
  min.dist = 0.8,
  spread = 1.1,
  verbose = FALSE
)

DimPlot(
  object,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
) + theme_bw()

table(object$seurat_clusters)

# 03. Major-cell annotation ----------------------------------------------------

# 03.1 Marker panels
major_marker_panels <- list(
  T_NK = c(
    "CD3D", "CD3E", "IL7R",
    "GNLY", "NKG7", "NCAM1"
  ),
  B = c(
    "CD19", "CD79A", "MS4A1"
  ),
  B_Plasma = c(
    "IGHG1"
  ),
  Myeloid = c(
    "CD68", "CD14", "CD163",
    "HLA-DRA", "FCGR3A"
  ),
  Endothelial = c(
    "PECAM1", "VWF"
  ),
  Stromal = c(
    "FGF7", "PDGFRA", "COL3A1",
    "ACTA2", "KCNJ8"
  ),
  Epithelial = c(
    "EPCAM", "KRT19"
  ),
  Mast = c(
    "CPA3", "KIT", "TPSB2"
  )
)

# 03.2 Marker analysis
DefaultAssay(object) <- "RNA"

Idents(object) <- "seurat_clusters"

major_genes <- unique(
  unlist(major_marker_panels, use.names = FALSE)
)

major_genes <- base::intersect(
  major_genes,
  rownames(object)
)

major_markers <- FindAllMarkers(
  object,
  assay = "RNA",
  features = major_genes,
  only.pos = FALSE,
  test.use = "roc",
  verbose = FALSE
)

head(major_markers)

# 03.3 Marker dot plot
major_marker_panels_detected <- lapply(
  major_marker_panels,
  intersect,
  rownames(object)
)

major_marker_panels_detected <- major_marker_panels_detected[
  lengths(major_marker_panels_detected) > 0
]

p_markers <- DotPlot(
  object,
  features = major_marker_panels_detected,
  assay = "RNA",
  group.by = "seurat_clusters"
) +
  RotatedAxis() +
  theme_bw()

# 03.4 Assign cell-type labels
major_final_cluster_map <- c(
  "0"  = "Epithelial",
  "1"  = "Epithelial",
  "2"  = "NK_T",
  "3"  = "Myeloid Cells",
  "4"  = "Fibroblast_Stromal Cells",
  "5"  = "Endothelial Cells",
  "6"  = "Fibroblast_Stromal Cells",
  "7"  = "B Cells",
  "8"  = "Plasma Cells",
  "9"  = "Mast Cells",
  "10" = "Epithelial"
)

object$cell_type <- unname(
  major_final_cluster_map[as.character(object$seurat_clusters)]
)

stopifnot(!anyNA(object$cell_type))

table(object$cell_type)

# 03.5 Annotation visualization
DotPlot(
  object,
  features = major_marker_panels_detected,
  assay = "RNA",
  group.by = "cell_type"
) + RotatedAxis()

DimPlot(
  object,
  reduction = "umap",
  group.by = "cell_type",
  label = TRUE
)

# 04. Export results -----------------------------------------------------------

saveRDS(object, file.path(OUT, "major_cell_annotated.rds"))

write.csv(
  major_markers,
  file.path(OUT, "major_cell_markers.csv"),
  row.names = FALSE
)
