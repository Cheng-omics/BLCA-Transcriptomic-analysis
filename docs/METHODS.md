# Analysis methods

Detailed analysis procedures and parameters are provided in the corresponding R scripts.

| Script | Analysis                                                                                                                                      |
| ------ | --------------------------------------------------------------------------------------------------------------------------------------------- |
| 01     | Per-sample RNA quality control, cell-cycle scoring, DoubletFinder doublet removal and Harmony integration.                                    |
| 02     | RNA normalization, covariate regression, dimensionality reduction, Harmony batch correction, clustering and major-cell annotation.                                      |
| 03     | B-cell clustering and annotation, MSigDB transcriptional program scoring and FOB subclustering.                                               |
| 04     | Pseudotime root selection, Slingshot pseudotime inference, Monocle3 graph reconstruction and CytoTRACE2 differentiation potential estimation. |
| 05     | SPOTlight and RCTD spatial deconvolution, TLS-50 scoring and OPTICS-based candidate TLS region identification.                                |
| 06     | Tfh module scoring, heatmaps and group-level visualization.                                                                                   |

## B-cell and FOB characterization

B-cell populations are annotated based on characteristic marker expression. MSigDB gene signatures are used to characterize follicular B-cell, MHC class II antigen presentation, germinal-center B-cell and plasma-cell transcriptional programs. FOB heterogeneity is further explored through subclustering and marker expression profiling.

## Trajectory analysis

Pseudotime root cells are selected by considering naive B-cell and germinal-center B-cell signature scores together with characteristic marker expression. Differentiation trajectories are inferred using Slingshot, with complementary trajectory graph reconstruction using Monocle3 and differentiation potential estimation using CytoTRACE2.

## Spatial analysis

SPOTlight and RCTD are used to estimate cell-type composition in Stereo-seq spatial transcriptomic data. Candidate TLS regions are identified by combining TLS-50 signature scoring with OPTICS-based spatial clustering. Spatial clustering diagnostics are performed to assess candidate region identification.

TLS-50 reference: Wu R et al. Comprehensive analysis of spatial architecture in primary liver cancer. *Sci Adv* 7, eabg3750 (2021). https://doi.org/10.1126/sciadv.abg3750

## Tfh gene modules

Literature-curated gene modules are used to characterize Tfh-associated transcriptional regulatory and functional programs.

References supporting the biological roles of the module genes:

- Bcl6, Maf; Cxcr5, Icos, Il21, Il21r, Cd40lg and Sh2d1a: Ma CS et al. The origins, function, and regulation of T follicular helper cells. *J Exp Med* 209, 1241–1253 (2012). https://doi.org/10.1084/jem.20120994
- Tox2: Xu W et al. The transcription factor Tox2 drives T follicular helper cell development via regulating chromatin accessibility. *Immunity* 51, 826–839.e5 (2019). https://doi.org/10.1016/j.immuni.2019.10.006
- Ascl2: Liu X et al. Transcription factor achaete-scute homologue 2 initiates follicular T-helper-cell development. *Nature* 507, 513–518 (2014). https://doi.org/10.1038/nature12910
- Lef1, Tcf7: Choi YS et al. LEF-1 and TCF-1 orchestrate T(FH) differentiation by regulating differentiation circuits upstream of the transcriptional repressor Bcl6. *Nat Immunol* 16, 980–990 (2015). https://doi.org/10.1038/ni.3226
