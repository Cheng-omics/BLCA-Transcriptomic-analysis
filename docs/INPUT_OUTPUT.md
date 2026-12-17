# Input and output

## Inputs

| Script | Input files                                                  |
| ------ | ------------------------------------------------------------ |
| 01     | `data/scRNA_samples.csv` and sample-level Seurat RDS objects |
| 02     | `data/integrated_scRNA.rds`                                  |
| 03     | `data/bcell.rds`, `data/fob.rds`                             |
| 04     | `data/bcell_annotated.rds`                                   |
| 05     | `data/spatial.rds`, `data/scRNA_reference.rds`               |
| 06     | `data/Cd4_bulk.rds`                                          |

### Input specifications

* **01:** Sample-level Seurat objects with raw RNA counts. Sample metadata contains `Sample`, `File` and `Expected_doublet_rate`.
* **02–03:** Seurat objects with the RNA assay and `orig.ident`, `percent.mt`, `S.Score` and `G2M.Score` metadata.
* **04:** Annotated B-cell Seurat object with RNA expression, `cell_type`, `RNA_snn` and UMAP.
* **05:** Stereo-seq bin50 data with raw spatial counts and `x`/`y` coordinates in DNB units (0.5 µm per unit), and a single-cell reference with raw RNA counts and `cell_type` annotations.
* **06:** An RDS list containing a raw gene count matrix (`counts`) and sample metadata (`sample_info`) with `Sample` and `Group` columns.

## Outputs

Results are saved in the corresponding subdirectories under `outputs/`.

| Script | Output directory            | Files                               |
| ------ | --------------------------- |------------------------------------------|
| 01     | `01_preprocessing/`         | `qc_scRNA.rds`, `integrated_scRNA.rds` |
| 02     | `02_major_cell_annotation/` | `major_cell_annotated.rds`, `major_cell_markers.csv`  |
| 03     | `03_bcell_fob_annotation/`  | `bcell_clustered.rds`, `bcell_annotated.rds`, `fob_clustered.rds` |
| 04     | `04_pseudotime/`            | `pseudotime_slingshot.csv`, `slingshot_lineages.csv`, `naive_b_root_scores.csv`, `naive_b_root_cells.csv`, `naive_gc_signature_genes.csv`, `root_msigdb_version.txt`, `slingshot_curves.csv`, `slingshot_fit.rds`, `monocle3_graph.rds`, `cytotrace2_scores.csv` |
| 05     | `05_spatial_analysis/`      | `prop_SPOTlight.csv`, `prop_RCTD.csv`, `radius_sweep.csv`, `tls_scores.csv`, `tls_spots.csv`, `tls_regions.csv` |
| 06     | `06_tfh_transcriptomics/`   | `TFH_module_scores.csv`  |
