# B-cell annotation and follicular B-cell subclustering

# 01. Setup --------------------------------------------------------------------

IN <- "data/bcell.rds"
IN_FOB <- "data/fob.rds"

OUT <- "outputs/03_bcell_fob_annotation"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# 02. B-cell clustering --------------------------------------------------------

# 02.1 Load B cells
obj <- readRDS(IN)

DefaultAssay(obj) <- "RNA"

# 02.2 Data normalization
obj <- NormalizeData(obj)

obj <- FindVariableFeatures(
  obj,
  selection.method = "vst",
  nfeatures = 3000,
  verbose = FALSE
)

obj <- ScaleData(
  obj,
  features = VariableFeatures(obj),
  vars.to.regress = c("percent.mt", "S.Score", "G2M.Score"),
  verbose = FALSE
)

# 02.3 PCA
obj <- RunPCA(obj, npcs = 50, verbose = FALSE)

ElbowPlot(obj, ndims = 50)

# 02.4 Harmony
obj <- RunHarmony(
  obj,
  group.by.vars = "orig.ident",
  nclust = 15,
  theta = 2,
  lambda = 1,
  max_iter = 20,
  .options = harmony_options(
    block.size = 0.1,
    max.iter.cluster = 100,
    epsilon.harmony = 1e-5,
    epsilon.cluster = 1e-5
  ),
  verbose = FALSE
)

# 02.5 Nearest-neighbor graph
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:22, verbose = FALSE)

# 02.6 Resolution assessment
obj <- FindClusters(
  obj,
  graph.name = "RNA_snn",
  resolution = c(0.1, 0.2, 0.3, 0.5, 0.8),
  verbose = FALSE
)

clustree(obj@meta.data, prefix = "RNA_snn_res.")

# 02.7 Final B-cell clustering
obj <- FindClusters(
  obj,
  graph.name = "RNA_snn",
  resolution = 0.1,
  verbose = FALSE
)

table(obj$seurat_clusters)

# 02.8 UMAP
obj <- RunUMAP(
  obj,
  reduction = "harmony",
  dims = 1:22,
  n.neighbors = 50,
  min.dist = 0.3,
  spread = 1,
  verbose = FALSE
)

DimPlot(
  obj,
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.2
)

DimPlot(
  obj,
  group.by = "orig.ident",
  pt.size = 0.1
)

# 02.9 Export clustered B cells
saveRDS(obj, file.path(OUT, "bcell_clustered.rds"))

# 03. B-cell annotation --------------------------------------------------------

# 03.1 Marker expression and cluster profiles
MK <- c(
  "MS4A1", "CD79A", "CR2",
  "FCER2", "TCL1A", "IGHD",
  "BCL6", "AICDA", "MZB1",
  "XBP1", "SDC1", "JCHAIN",
  "CD27", "ITGAX", "HLA-DRA"
)
DotPlot(
  obj,
  features = base::intersect(MK, rownames(obj)),
  group.by = "seurat_clusters"
)

clu <- as.character(obj$seurat_clusters)

# 03.2 Marker-guided annotation
B_CLUSTER_MAP <- c(
  "0" = "FOB",
  "1" = "GCB",
  "2" = "Pcs",
  "3" = "FOB",
  "4" = "FOB"
)

stopifnot(all(clu %in% names(B_CLUSTER_MAP)))

obj$cell_type <- unname(B_CLUSTER_MAP[clu])

print(table(obj$cell_type))

DimPlot(
  obj,
  group.by = "cell_type",
  pt.size = 0.2
)

# 04. B-cell transcriptional program scoring -----------------------------------

# 04.1 MSigDB gene signatures
FOB_MOD_SETS <- c(
  Follicular = "GSE11961_FOLLICULAR_BCELL_VS_GERMINAL_CENTER_BCELL_DAY40_UP",
  MHCII      = "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EXOGENOUS_PEPTIDE_ANTIGEN_VIA_MHC_CLASS_II",
  GC         = "GSE12366_GC_VS_NAIVE_BCELL_UP",
  Plasma     = "GSE12366_PLASMA_CELL_VS_NAIVE_BCELL_UP"
)

msig_c7 <- msigdbr::msigdbr(
  species = "Homo sapiens",
  collection = "C7",
  subcollection = "IMMUNESIGDB"
)

msig_c5 <- msigdbr::msigdbr(
  species = "Homo sapiens",
  collection = "C5"
)

mod_list <- lapply(FOB_MOD_SETS, function(id) {
  src <- if (startsWith(id, "GOBP_")) msig_c5 else msig_c7
  base::intersect(
    unique(src$gene_symbol[src$gs_name == id]),
    rownames(obj)
  )
})

stopifnot(all(lengths(mod_list) > 0L))

# 04.2 Module scoring
obj <- AddModuleScore(
  obj,
  features = mod_list,
  assay = "RNA",
  ctrl = 50,
  seed = 42,
  name = "FOBMOD_"
)

sc <- paste0("FOBMOD_", seq_along(mod_list))
clu <- factor(as.character(obj$seurat_clusters))

# Cluster-level mean module scores
mod <- sapply(sc, function(x) {
  tapply(obj@meta.data[[x]], clu, mean)
})

colnames(mod) <- names(mod_list)

# Z-standardization across clusters
zmat <- scale(mod)
zmat[, which(attr(zmat, "scaled:scale") == 0)] <- 0

# 04.3 Program score heatmap
heat_df <- as.data.frame(as.table(zmat))
colnames(heat_df) <- c("Cluster", "Program", "Z_score")

cluster_labels <- setNames(
  paste0(
    rownames(zmat), " - ",
    B_CLUSTER_MAP[rownames(zmat)]
  ),
  rownames(zmat)
)

ggplot(heat_df, aes(Cluster, Program, fill = Z_score)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "steelblue",
    mid = "white",
    high = "firebrick",
    midpoint = 0
  ) +
  scale_x_discrete(labels = cluster_labels) +
  theme_bw()

saveRDS(obj, file.path(OUT, "bcell_annotated.rds"))

# 05. FOB subclustering --------------------------------------------------------

# 05.1 Load follicular B cells
fob_obj <- readRDS(IN_FOB)
DefaultAssay(fob_obj) <- "RNA"

# 05.2 SCTransform normalization
set.seed(42)
fob_obj <- SCTransform(
  fob_obj,
  assay = "RNA",
  vars.to.regress = c("percent.mt", "S.Score", "G2M.Score"),
  verbose = FALSE
)
DefaultAssay(fob_obj) <- "SCT"

# 05.3 PCA
fob_obj <- RunPCA(fob_obj, assay = "SCT", npcs = 30, verbose = FALSE)

ElbowPlot(fob_obj, ndims = 30)

# 05.4 Harmony batch correction
fob_obj <- RunHarmony(
  fob_obj,
  group.by.vars = "orig.ident",
  nclust = 15,
  theta = 2,
  lambda = 1,
  max_iter = 20,
  verbose = FALSE
)

# 05.5 Graph construction and resolution assessment
fob_obj <- FindNeighbors(
  fob_obj,
  reduction = "harmony",
  dims = 1:5,
  k.param = 20,
  verbose = FALSE
)
fob_obj <- FindClusters(
  fob_obj,
  graph.name = "SCT_snn",
  resolution = c(0.1, 0.2, 0.3, 0.5),
  algorithm = 1,
  verbose = FALSE
)
clustree(fob_obj@meta.data, prefix = "SCT_snn_res.")

# 05.6 Final FOB clustering and UMAP
fob_obj <- FindClusters(
  fob_obj,
  graph.name = "SCT_snn",
  resolution = 0.3,
  algorithm = 1,
  verbose = FALSE
)
table(fob_obj$seurat_clusters)
fob_obj <- RunUMAP(
  fob_obj,
  reduction = "harmony",
  dims = 1:5,
  n.neighbors = 30,
  min.dist = 0.3,
  spread = 1,
  verbose = FALSE
)
DimPlot(
  fob_obj,
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.3
)

# 05.7 FOB cluster characterization
DefaultAssay(fob_obj) <- "RNA"

FOB_MK <- c(
  "MS4A1", "CD79A", "CR2",
  "FCER2", "TCL1A", "IGHD",
  "FCRL1", "HLA-DRA", "HLA-DRB1",
  "HLA-DPA1", "HLA-DPB1", "HLA-DQA1",
  "HLA-DQB1", "CD74", "BCL6",
  "AICDA", "RGS13", "MKI67",
  "MZB1", "XBP1", "SDC1",
  "JCHAIN", "CD27", "ITGAX"
)

FOB_MK <- base::intersect(FOB_MK, rownames(fob_obj))

DotPlot(
  fob_obj,
  features = FOB_MK,
  assay = "RNA",
  group.by = "seurat_clusters"
) + RotatedAxis()

# 05.8 FOB subcluster identification
fob_obj$fob_subtype <- paste0("FOB_", fob_obj$seurat_clusters)

table(fob_obj$fob_subtype)

DimPlot(
  fob_obj,
  group.by = "fob_subtype",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.3
)

# 06. Export results -----------------------------------------------------------

DefaultAssay(fob_obj) <- "SCT"

saveRDS(fob_obj, file.path(OUT, "fob_clustered.rds"))
