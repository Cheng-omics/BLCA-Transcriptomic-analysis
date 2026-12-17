# 05_spatial_analysis.R
# Spatial deconvolution and TLS identification
# Spatial input: a Stereo-seq bin50 section with raw counts and x/y coordinates.
# Reference input: RNA counts and cell-type annotations.

# 01. Setup --------------------------------------------------------------------

options(future.globals.maxSize = 64 * 1024^3)
set.seed(42)

PROJECT_DIR <- "."
DATA_DIR <- file.path(PROJECT_DIR, "data")
OUT <- file.path(PROJECT_DIR, "outputs", "05_spatial_analysis")

IN_SPATIAL <- file.path(DATA_DIR, "spatial.rds")
SC_RDS <- file.path(DATA_DIR, "scRNA_reference.rds")

LABEL_COL <- "cell_type"

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# 02. Data preparation ---------------------------------------------------------

# 02.1 Load spatial data
sp <- readRDS(IN_SPATIAL)
DefaultAssay(sp) <- "Spatial"

# 02.2 Spot quality control and coordinates
SPOT_MIN_COUNTS <- 100
SPOT_MIN_GENES <- 50
SPOT_MAX_MT <- 25

cnt <- as(GetAssayData(sp, assay = "Spatial", layer = "counts"), "dgCMatrix")

tot <- Matrix::colSums(cnt)
ng <- Matrix::colSums(cnt > 0)
mtg <- grep("^MT-", rownames(cnt), value = TRUE)
if (!length(mtg)) warning("No mitochondrial genes matched")
pmt <- 100 * Matrix::colSums(cnt[mtg, , drop = FALSE]) / pmax(tot, 1)

keep <- tot >= SPOT_MIN_COUNTS & ng >= SPOT_MIN_GENES & pmt <= SPOT_MAX_MT

cnt <- cnt[, keep, drop = FALSE]
sp <- subset(sp, cells = colnames(cnt))
cnt <- cnt[, colnames(sp), drop = FALSE]

meta_sp <- sp@meta.data[colnames(cnt), , drop = FALSE]
xy <- data.frame(
  spot = colnames(cnt),
  x = as.numeric(as.character(meta_sp$x)),
  y = as.numeric(as.character(meta_sp$y)),
  stringsAsFactors = FALSE
)
stopifnot(all(is.finite(xy$x)), all(is.finite(xy$y)))

# 02.3 Prepare the single-cell reference
sc <- readRDS(SC_RDS)
DefaultAssay(sc) <- "RNA"

sc_cnt <- as(GetAssayData(sc, assay = "RNA", layer = "counts"), "dgCMatrix")

ct <- as.character(sc@meta.data[colnames(sc_cnt), LABEL_COL])

sc_types <- factor(ct)
names(sc_types) <- colnames(sc_cnt)

table(sc_types)

shared <- base::intersect(rownames(sc_cnt), rownames(cnt))

rm(sc, ct)
invisible(gc())

# 03. SPOTlight deconvolution --------------------------------------------------

# 03.1 SPOTlight parameters
SPOTLIGHT_HVG <- 2000
SPOTLIGHT_AUC <- 0.8
SPOTLIGHT_MIN_PROP <- 0.04
SPOTLIGHT_MAXIT <- 200
SPOTLIGHT_SEED <- 42

# 03.2 Select variable genes and cell-type markers
set.seed(SPOTLIGHT_SEED)

sce <- SingleCellExperiment::SingleCellExperiment(
  assays = list(counts = sc_cnt),
  colData = S4Vectors::DataFrame(
    cell_type = sc_types, row.names = colnames(sc_cnt)
  )
)

sce <- scuttle::logNormCounts(sce)
hvg <- scran::getTopHVGs(scran::modelGeneVar(sce), n = SPOTLIGHT_HVG)
scores <- scran::scoreMarkers(sce, groups = sc_types)

mgs <- do.call(rbind, lapply(names(scores), function(ct) {
  s <- as.data.frame(scores[[ct]])
  data.frame(
    gene = rownames(s),
    cluster = ct,
    mean.AUC = s$mean.AUC,
    stringsAsFactors = FALSE
  )
}))
mgs <- mgs[is.finite(mgs$mean.AUC) & mgs$mean.AUC > SPOTLIGHT_AUC, ,
           drop = FALSE]

hvg <- base::intersect(hvg, shared)
mgs <- mgs[mgs$gene %in% shared, , drop = FALSE]
stopifnot(length(hvg) > 0L, all(levels(sc_types) %in% mgs$cluster))
table(mgs$cluster)

rm(sce, scores)
invisible(gc())

# 03.3 Run SPOTlight
set.seed(SPOTLIGHT_SEED)

res <- SPOTlight::SPOTlight(
  x = sc_cnt[shared, , drop = FALSE],
  y = cnt[shared, , drop = FALSE],
  groups = sc_types,
  mgs = mgs,
  hvg = hvg,
  gene_id = "gene",
  group_id = "cluster",
  weight_id = "mean.AUC",
  min_prop = SPOTLIGHT_MIN_PROP,
  maxit = SPOTLIGHT_MAXIT,
  verbose = TRUE
)

# 03.4 Extract and export cell-type proportions
w_spotlight <- as.matrix(res$mat)

stopifnot(
  nrow(w_spotlight) > 0L,
  !is.null(rownames(w_spotlight)),
  !anyDuplicated(rownames(w_spotlight)),
  !anyDuplicated(colnames(w_spotlight)),
  all(rownames(w_spotlight) %in% colnames(cnt)),
  all(levels(sc_types) %in% colnames(w_spotlight)),
  all(is.finite(w_spotlight)),
  all(w_spotlight >= 0)
)

spots_sl <- colnames(cnt)[colnames(cnt) %in% rownames(w_spotlight)]
w_spotlight <- w_spotlight[spots_sl, levels(sc_types), drop = FALSE]
summary(rowSums(w_spotlight))

out_sl <- data.frame(
  spot = rownames(w_spotlight),
  x = xy$x[match(rownames(w_spotlight), xy$spot)],
  y = xy$y[match(rownames(w_spotlight), xy$spot)],
  as.data.frame(w_spotlight),
  check.names = FALSE
)
fwrite(out_sl, file.path(OUT, "prop_SPOTlight.csv"))

# 03.5 Spatial visualization
plot_data <- reshape2::melt(
  out_sl,
  id.vars = c("spot", "x", "y"),
  variable.name = "Cell_type",
  value.name = "Proportion"
)

ggplot(plot_data, aes(x, y, color = Proportion)) +
  geom_point(size = 0.5) +
  facet_wrap(~ Cell_type) +
  scale_color_continuous(limits = c(0, 1)) +
  coord_fixed()

rm(res)
invisible(gc())

# 04. RCTD deconvolution -------------------------------------------------------

# 04.1 RCTD parameters
RCTD_SEED <- 42

set.seed(RCTD_SEED)

# 04.2 Construct RCTD reference and spatial input
ref <- spacexr::Reference(
  counts = sc_cnt,
  cell_types = sc_types
)
table(ref@cell_types)
stopifnot(all(levels(sc_types) %in% ref@cell_types))

spots <- colnames(cnt)
coords <- data.frame(
  x = xy$x[match(spots, xy$spot)],
  y = xy$y[match(spots, xy$spot)],
  row.names = spots
)
puck <- spacexr::SpatialRNA(
  coords = coords,
  counts = cnt[, spots, drop = FALSE]
)

# 04.3 Run RCTD
rctd <- spacexr::create.RCTD(puck, ref)
rctd <- spacexr::run.RCTD(rctd)

# 04.4 Normalize and export cell-type weights
raw_w <- as.matrix(rctd@results$weights)
w_rctd <- as.matrix(spacexr::normalize_weights(raw_w))

stopifnot(
  nrow(w_rctd) > 0L,
  !is.null(rownames(w_rctd)),
  !anyDuplicated(rownames(w_rctd)),
  !anyDuplicated(colnames(w_rctd)),
  all(rownames(w_rctd) %in% colnames(cnt)),
  all(levels(sc_types) %in% colnames(w_rctd)),
  all(is.na(w_rctd) | (is.finite(w_rctd) & w_rctd >= 0))
)

spots_rc <- colnames(cnt)[colnames(cnt) %in% rownames(w_rctd)]
w_rctd <- w_rctd[spots_rc, levels(sc_types), drop = FALSE]
summary(rowSums(w_rctd))

out_rctd <- data.frame(
  spot = rownames(w_rctd),
  x = xy$x[match(rownames(w_rctd), xy$spot)],
  y = xy$y[match(rownames(w_rctd), xy$spot)],
  as.data.frame(w_rctd),
  check.names = FALSE
)
fwrite(out_rctd, file.path(OUT, "prop_RCTD.csv"))

# 04.5 Spatial visualization
plot_data <- reshape2::melt(
  out_rctd,
  id.vars = c("spot", "x", "y"),
  variable.name = "Cell_type",
  value.name = "Proportion"
)

ggplot(plot_data, aes(x, y, color = Proportion)) +
  geom_point(size = 0.5) +
  facet_wrap(~ Cell_type) +
  scale_color_continuous(limits = c(0, 1)) +
  coord_fixed()

# 05. TLS identification -------------------------------------------------------

# Section-specific clustering parameters.

# 05.1 TLS scoring and spatial clustering parameters
TLS_MIN_GENES <- 30
TLS_CTRL <- 50
TLS_NBIN <- 24
TLS_SEED <- 1234
Q <- 0.90

MIN_NEIGHBORS <- 10
MIN_REGION <- 75
RADIUS <- 300

MULT <- c(
  0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5,
  3, 4, 5, 6, 8, 10, 12, 15,
  20, 25
)
MIN_REGIONS <- c(50, 75, 150, 300)

# 05.2 Calculate TLS-50 signature scores for candidate region identification
DefaultAssay(sp) <- "Spatial"
sp <- NormalizeData(sp, assay = "Spatial", verbose = FALSE)

# Wu et al., Science Advances (2021), DOI: 10.1126/sciadv.abg3750
TLS50 <- c(
  "FDCSP", "CR2", "CXCL13", "LTF", "CD52",
  "MS4A1", "CCL19", "LINC00926", "LTB", "CORO1A",
  "CD79B", "TXNIP", "CD19", "LIMD2", "CD37",
  "ARHGAP45", "BLK", "TMC8", "CCL21", "PTPN6",
  "ATP2A3", "IGHM", "SPIB", "TMSB4X", "CXCR4",
  "NCF1", "CD79A", "ARHGAP9", "DEF6", "EVL",
  "TBC1D10C", "RASAL3", "INPP5D", "RNASET2", "RASGRP2",
  "TNFRSF13C", "RAC2", "CD22", "ARHGEF1", "AC103591.3",
  "TRAF3IP3", "HLA-DQB1", "CD53", "ARHGAP4", "TRBC2",
  "POU2AF1", "TRAF5", "OGA", "FCRL3", "HLA-DQA1"
)

tls_genes <- base::intersect(TLS50, rownames(sp[["Spatial"]]))
stopifnot(length(tls_genes) >= TLS_MIN_GENES)

sp <- AddModuleScore(
  sp,
  features = list(tls_genes),
  assay = "Spatial",
  ctrl = TLS_CTRL,
  nbin = TLS_NBIN,
  seed = TLS_SEED,
  name = "TLS50_"
)
sp$TLS_score <- sp$TLS50_1
sp$TLS50_1 <- NULL

summary(sp$TLS_score)

d <- data.frame(
  spot = colnames(sp),
  x = xy$x[match(colnames(sp), xy$spot)],
  y = xy$y[match(colnames(sp), xy$spot)],
  TLS_score = as.numeric(sp$TLS_score)
)

# 05.3 Select high-scoring candidate spots
cut_q <- as.numeric(quantile(d$TLS_score, Q))
hi <- d[d$TLS_score > cut_q, , drop = FALSE]
positions <- as.matrix(hi[, c("x", "y"), drop = FALSE])

# 05.4 Radius diagnostics
# Second-nearest-neighbor distances
stopifnot(nrow(hi) >= max(3L, MIN_NEIGHBORS))
nn <- dbscan::kNN(positions, k = 2)$dist[, 2]
med_nn <- median(nn)

grid <- unique(round(med_nn * MULT))
grid <- sort(unique(c(grid[grid > 0 & grid < RADIUS], RADIUS, 400, 500)))

# OPTICS radius sweep
sweep <- do.call(rbind, lapply(grid, function(r) {

  topo <- dbscan::optics(
    positions,
    eps = r,
    minPts = MIN_NEIGHBORS
  )

  mem <- dbscan::extractDBSCAN(topo, eps_cl = r)$cluster
  sz <- table(mem[mem > 0])

  out <- data.frame(
    radius = r,
    n_clusters_any = length(sz),
    max_region_spots = max(c(0, sz)),
    covered_spots = sum(sz)
  )

  for (m in MIN_REGIONS) {
    out[[paste0("n_ge_", m)]] <- sum(sz >= m)
  }

  out
}))

print(sweep)

fwrite(sweep, file.path(OUT, "radius_sweep.csv"))

# Radius diagnostic plot
ggplot(sweep, aes(radius, .data[[paste0("n_ge_", MIN_REGION)]])) +
  geom_line() + geom_point() +
  geom_vline(xintercept = RADIUS, linetype = 2) +
  scale_x_log10() +
  labs(x = "Radius (coordinate units)",
       y = "Number of candidate TLS regions")

# 05.5 Identify candidate TLS regions with OPTICS
topo <- dbscan::optics(
  positions,
  eps = RADIUS,
  minPts = MIN_NEIGHBORS
)

mem <- dbscan::extractDBSCAN(topo, eps_cl = RADIUS)$cluster
sizes <- table(mem[mem > 0])
accepted <- as.integer(names(sizes)[sizes >= MIN_REGION])
hi$TLS_region <- ifelse(mem %in% accepted, as.character(mem), "0")

# 05.6 TLS region annotation and summary
d$TLS_region <- hi$TLS_region[match(d$spot, hi$spot)]
d$TLS_region[is.na(d$TLS_region)] <- "0"

# Inside: high-scoring spots in retained clusters; outside: all other spots.
d$where <- ifelse(d$TLS_region != "0", "inside", "outside")

regions <- as.data.table(hi)[
  TLS_region != "0",
  .(
    n_spots = .N,
    mean_score = mean(TLS_score),
    x_center = mean(x),
    y_center = mean(y)
  ),
  by = TLS_region
][order(-n_spots)]

print(regions)

# 05.7 Visualize candidate TLS regions
ggplot(d, aes(x, y, color = where)) +
  geom_point(size = 0.5) +
  coord_fixed()

# 05.8 Export results
fwrite(d, file.path(OUT, "tls_scores.csv"))
fwrite(hi, file.path(OUT, "tls_spots.csv"))
fwrite(regions, file.path(OUT, "tls_regions.csv"))
