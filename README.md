# BLCA transcriptomic analyses

R scripts for human single-cell RNA-seq and Stereo-seq spatial transcriptomic analyses of bladder cancer (BLCA), including B-cell and follicular B-cell (FOB) characterization, trajectory inference, spatial deconvolution and candidate tertiary lymphoid structure (TLS) identification. The repository also includes mouse Tfh bulk RNA-seq signature analysis.

## Repository structure

* `code/`: R analysis scripts (00–06).
* `docs/`: input/output specifications, package versions and analysis methods.

## Running the analysis

From the repository root, load the required packages:

```r
source("code/00_environment.R")
```

Run an analysis module with its prepared inputs, for example:

```r
source("code/03_bcell_fob_annotation.R")
```

Prepare the inputs, including upstream outputs and cell subsets, as specified in [INPUT_OUTPUT.md](docs/INPUT_OUTPUT.md).

Results are written to script-specific directories under `outputs/`. Run plotting sections interactively to inspect the visualizations. Selected statistical plots were generated using GraphPad Prism.

## Documentation

* [Input and output specifications](docs/INPUT_OUTPUT.md)
* [Package versions](docs/PACKAGE.md)
* [Analysis methods](docs/METHODS.md)

