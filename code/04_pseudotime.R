# B-cell differentiation trajectories and developmental potential

# 01. Setup --------------------------------------------------------------------

IN <- "data/bcell_annotated.rds"
object <- readRDS(IN)
DefaultAssay(object) <- "RNA"

OUT <- "outputs/04_pseudotime"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# 02. Candidate trajectory root identification ---------------------------------

# 02.1 High-resolution B-cell clustering
scoring_object <- object

if (!"RNA_snn_res.3" %in% colnames(scoring_object@meta.data)) {
  scoring_object <- FindClusters(
    scoring_object,
    graph.name = "RNA_snn",
    resolution = 3,
    random.seed = 1234,
    verbose = FALSE
  )
}

cells <- colnames(scoring_object)
cluster_labels <- as.character(scoring_object$RNA_snn_res.3)

# 02.2 Naive B and GC B gene signatures
msig <- msigdbr(
  species = "Homo sapiens",
  collection = "C7",
  subcollection = "IMMUNESIGDB"
)

gene_sets <- list(
  Naive = base::intersect(
    unique(msig$gene_symbol[
      msig$gs_name == "GSE12366_NAIVE_VS_MEMORY_BCELL_UP"
    ]),
    rownames(scoring_object[["RNA"]])
  ),
  GC = base::intersect(
    unique(msig$gene_symbol[
      msig$gs_name == "GSE12366_GC_VS_NAIVE_BCELL_UP"
    ]),
    rownames(scoring_object[["RNA"]])
  )
)

lengths(gene_sets)
stopifnot(all(lengths(gene_sets) >= 15L))

# 02.3 Signature scoring
scoring_object <- AddModuleScore(
  scoring_object,
  features = unname(gene_sets),
  assay = "RNA",
  name = "PT_NaiveGC",
  ctrl = 50,
  seed = 1234
)

cell_scores <- data.frame(
  cluster = cluster_labels,
  Naive = scoring_object$PT_NaiveGC1,
  GC = scoring_object$PT_NaiveGC2
)

# 02.4 Cluster-level signature scoring
scores <- aggregate(
  cbind(Naive, GC) ~ cluster,
  data = cell_scores,
  FUN = mean
)

scores$n_cells <- as.integer(
  table(cluster_labels)[scores$cluster]
)

stopifnot(
  sd(scores$Naive) > 0,
  sd(scores$GC) > 0
)

scores$Naive_Z <- as.numeric(scale(scores$Naive))
scores$GC_Z <- as.numeric(scale(scores$GC))
scores$Naive_minus_GC <- scores$Naive_Z - scores$GC_Z

scores <- scores[
  order(-scores$Naive_minus_GC, scores$cluster),
]

scores$rank <- seq_len(nrow(scores))
rownames(scores) <- NULL

# 02.5 Trajectory root selection
n_top <- max(1L, ceiling(nrow(scores) * 0.05))

root_clusters <- as.character(
  scores$cluster[seq_len(n_top)]
)

root_cells <- cells[
  cluster_labels %in% root_clusters
]

scores$selected_root <- scores$cluster %in% root_clusters

print(scores, row.names = FALSE)

pt_obj <- object

pt_obj$PT_res3_cluster <- cluster_labels
pt_obj$cell_type_traj <- as.character(pt_obj$cell_type)

# Assess candidate root-cell identity using signature scores and marker expression.
pt_obj$cell_type_traj[
  colnames(pt_obj) %in% root_cells
] <- "Naive B (Resting)"

# 03. Slingshot trajectory inference -------------------------------------------

# 03.1 Fit trajectories
coordinates <- Embeddings(
  pt_obj,
  reduction = "umap"
)[cells, 1:2, drop = FALSE]

labels <- as.character(
  pt_obj@meta.data[cells, "cell_type_traj"]
)

fit <- slingshot(
  coordinates,
  clusterLabels = factor(labels),
  start.clus = "Naive B (Resting)",
  end.clus = NULL,
  shrink = FALSE,
  stretch = 3,
  approx_points = 150L,
  extend = "n",
  reweight = TRUE
)

# 03.2 Extract pseudotime and lineage weights
pt <- as.matrix(slingPseudotime(fit))
weights <- as.matrix(slingCurveWeights(fit))

stopifnot(
  nrow(pt) == length(cells),
  nrow(weights) == length(cells),
  ncol(pt) == ncol(weights)
)

if (!is.null(rownames(pt))) pt <- pt[cells, , drop = FALSE]
if (!is.null(rownames(weights))) weights <- weights[cells, , drop = FALSE]

rownames(pt) <- cells
rownames(weights) <- cells

lineages <- slingLineages(fit)

print(lineages)

# 03.3 Cell-level and lineage tables
by_cell <- data.frame(
  cell = rep(cells, times = ncol(pt)),
  lineage = rep(
    paste0("lineage_", seq_len(ncol(pt))),
    each = length(cells)
  ),
  cell_type = rep(labels, times = ncol(pt)),
  pseudotime = as.vector(pt),
  curve_weight = as.vector(weights)
)

by_lineage <- data.frame(
  lineage = paste0("lineage_", seq_along(lineages)),
  path = vapply(
    lineages,
    paste,
    collapse = " > ",
    FUN.VALUE = character(1)
  )
)

# 03.4 Extract fitted curves
curves <- slingCurves(fit)

curve_tables <- vector("list", length(curves))

for (k in seq_along(curves)) {
  curve <- curves[[k]]
  xy <- curve$s[curve$ord, , drop = FALSE]

  curve_tables[[k]] <- data.frame(
    lineage = paste0("lineage_", k),
    point = seq_len(nrow(xy)),
    UMAP_1 = xy[, 1],
    UMAP_2 = xy[, 2]
  )
}

curve_df <- do.call(rbind, curve_tables)

# 03.5 Trajectory visualization
plot(
  coordinates,
  col = as.integer(factor(labels)),
  pch = 16,
  asp = 1
)

lines(SlingshotDataSet(fit), lwd = 2, col = "black")

# 03.6 Export Slingshot results
write.csv(
  by_cell,
  file.path(OUT, "pseudotime_slingshot.csv"),
  row.names = FALSE
)

write.csv(
  by_lineage,
  file.path(OUT, "slingshot_lineages.csv"),
  row.names = FALSE
)

write.csv(
  scores,
  file.path(OUT, "naive_b_root_scores.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(cell = root_cells),
  file.path(OUT, "naive_b_root_cells.csv"),
  row.names = FALSE
)

genes <- data.frame(
  signature = rep(names(gene_sets), times = lengths(gene_sets)),
  gene = unlist(gene_sets, use.names = FALSE)
)

write.csv(
  genes,
  file.path(OUT, "naive_gc_signature_genes.csv"),
  row.names = FALSE
)

writeLines(
  as.character(unique(msig$db_version)),
  file.path(OUT, "root_msigdb_version.txt")
)

write.csv(
  curve_df,
  file.path(OUT, "slingshot_curves.csv"),
  row.names = FALSE
)

saveRDS(fit, file.path(OUT, "slingshot_fit.rds"))

# 04. Monocle3 trajectory reconstruction ---------------------------------------

# Reconstruct the trajectory graph on the same UMAP.

# 04.1 Construct cell data set
counts <- LayerData(object, assay = "RNA", layer = "counts")
cells <- colnames(counts)

cds <- new_cell_data_set(
  counts,
  cell_metadata = object@meta.data[cells, , drop = FALSE],
  gene_metadata = data.frame(
    gene_short_name = rownames(counts),
    row.names = rownames(counts)
  )
)

reducedDims(cds)$UMAP <- Embeddings(object, "umap")[cells, 1:2, drop = FALSE]

if ("pca" %in% names(object@reductions)) {
  reducedDims(cds)$PCA <- Embeddings(object, "pca")[cells, , drop = FALSE]
}

# 04.2 Trajectory graph reconstruction
cds <- cluster_cells(cds)

cds <- learn_graph(
  cds,
  use_partition = TRUE,
  close_loop = FALSE,
  learn_graph_control = list(
    minimal_branch_len = 10,
    prune_graph = TRUE
  )
)

# 04.3 Trajectory visualization
plot_cells(
  cds,
  color_cells_by = "cell_type",
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
)

# 04.4 Export results
saveRDS(cds, file.path(OUT, "monocle3_graph.rds"))

# 05. CytoTRACE2 differentiation potential -------------------------------------

# 05.1 Differentiation potential estimation
counts <- LayerData(object, assay = "RNA", layer = "counts")

# Remove genes with no detectable expression.
keep <- Matrix::rowSums(counts > 0) > 0
counts <- counts[keep, , drop = FALSE]

# Estimate differentiation potential independently of the trajectory root.
cyto <- cytotrace2(
  as.data.frame(as.matrix(counts)),
  species = "human",
  is_seurat = FALSE
)

cyto <- as.data.frame(cyto)

stopifnot(
  !anyDuplicated(rownames(cyto)),
  setequal(rownames(cyto), colnames(object))
)

# 05.2 Cell-level differentiation potential scores
cyto$cell <- rownames(cyto)

cyto$cell_type <- as.character(
  object@meta.data[cyto$cell, "cell_type"]
)

object$CytoTRACE2_Score <- cyto[colnames(object), "CytoTRACE2_Score"]
object$CytoTRACE2_Relative <- cyto[colnames(object), "CytoTRACE2_Relative"]
object$CytoTRACE2_Potency <- cyto[colnames(object), "CytoTRACE2_Potency"]

# 05.3 Visualization
FeaturePlot(
  object,
  features = "CytoTRACE2_Score",
  reduction = "umap",
  order = TRUE
)

VlnPlot(
  object,
  features = "CytoTRACE2_Score",
  group.by = "cell_type",
  pt.size = 0
)

# 05.4 Export results
write.csv(
  cyto,
  file.path(OUT, "cytotrace2_scores.csv"),
  row.names = FALSE
)
