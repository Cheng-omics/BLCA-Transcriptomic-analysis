# Tfh transcriptomic analysis

# 01. Setup --------------------------------------------------------------------

# Input RDS contains a prepared count matrix and sample metadata.
# sample_info: sample metadata with Sample and Group columns.

bulk <- readRDS("data/Cd4_bulk.rds")

counts <- as.matrix(bulk$counts)
sample_info <- bulk$sample_info

samples <- as.character(sample_info$Sample)
group <- factor(sample_info$Group, levels = unique(sample_info$Group))

counts <- counts[, samples, drop = FALSE]

OUT <- "outputs/06_tfh_transcriptomics"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# Literature-curated Tfh transcriptional regulators
TFH_TF_positive <- c(
  "Bcl6", "Tox2", "Maf", "Ascl2", "Lef1", "Tcf7"
)

# Literature-curated Tfh-associated functional genes
TFH_function_positive <- c(
  "Cxcr5", "Icos", "Il21", "Il21r", "Cd40lg", "Sh2d1a"
)

# 02. Count normalization ------------------------------------------------------

# TMM normalization and logCPM transformation
dge <- DGEList(counts = counts, group = group)
dge <- calcNormFactors(dge)
analysis_mat <- cpm(dge, log = TRUE, prior.count = 1)

# 03. Tfh module scoring -------------------------------------------------------

# 03.1 Signature gene selection
gene_sd <- apply(analysis_mat, 1, sd)
valid_genes <- rownames(analysis_mat)[is.finite(gene_sd) & gene_sd > 0]

tf_genes <- base::intersect(TFH_TF_positive, valid_genes)
function_genes <- base::intersect(TFH_function_positive, valid_genes)

stopifnot(length(tf_genes) > 0L, length(function_genes) > 0L)

print(
  c(
    TFH_TF = length(tf_genes),
    TFH_function = length(function_genes)
  )
)

# 03.2 Gene-wise Z-standardization and module scoring
z_tf <- t(scale(t(analysis_mat[tf_genes, , drop = FALSE])))
z_func <- t(scale(t(analysis_mat[function_genes, , drop = FALSE])))

score_df <- data.frame(
  Sample = colnames(analysis_mat),
  Group = group,
  TFH_TF_positive = colMeans(z_tf),
  TFH_function_positive = colMeans(z_func)
)

# 04. Tfh signature heatmap ----------------------------------------------------

# 04.1 Clip Z-scores for visualization
z_tf[z_tf > 1.5] <- 1.5
z_tf[z_tf < -1.5] <- -1.5

z_func[z_func > 1.5] <- 1.5
z_func[z_func < -1.5] <- -1.5

# Cluster genes independently within each module.
if (nrow(z_tf) > 1L) {
  z_tf <- z_tf[
    hclust(dist(z_tf), method = "complete")$order,
    , drop = FALSE
  ]
}

if (nrow(z_func) > 1L) {
  z_func <- z_func[
    hclust(dist(z_func), method = "complete")$order,
    , drop = FALSE
  ]
}

# 04.2 Heatmap visualization
heat_df <- reshape2::melt(
  rbind(z_tf, z_func),
  varnames = c("Gene", "Sample"),
  value.name = "Z_score",
  as.is = TRUE
)

heat_df$Module <- factor(
  ifelse(
    heat_df$Gene %in% tf_genes,
    "Tfh transcriptional regulators",
    "Tfh functional genes"
  ),
  levels = c(
    "Tfh transcriptional regulators",
    "Tfh functional genes"
  )
)

heat_df$Group <- group[match(heat_df$Sample, samples)]

heat_df$Sample <- factor(
  heat_df$Sample,
  levels = samples[order(group)]
)

heat_df$Gene <- factor(
  heat_df$Gene,
  levels = rev(c(rownames(z_tf), rownames(z_func)))
)

ggplot(heat_df, aes(Sample, Gene, fill = Z_score)) +
  geom_tile() +
  facet_grid(Module ~ Group, scales = "free", space = "free") +
  scale_fill_gradient2(
    low = "steelblue",
    mid = "white",
    high = "firebrick",
    midpoint = 0,
    limits = c(-1.5, 1.5)
  ) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

# 05. Module score visualization -----------------------------------------------

score_long <- reshape2::melt(
  score_df,
  id.vars = c("Sample", "Group"),
  variable.name = "Module",
  value.name = "Score"
)

# Group means, SEM and individual sample scores.
ggplot(score_long, aes(Group, Score)) +
  stat_summary(fun = mean, geom = "col", aes(fill = Group)) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
  geom_jitter(width = 0.1, height = 0) +
  facet_wrap(~ Module) +
  labs(x = NULL, y = "Mean gene Z-score")

# 06. Export results -----------------------------------------------------------

write.csv(
  score_df,
  file.path(OUT, "TFH_module_scores.csv"),
  row.names = FALSE
)
