# 2027 FCDB | Mouse SMG single-cell figure code

Reanalysis code for Figure 4, Supplementary Figure S2 and Supplementary Figure S3. The native atlas (E14–P1) is GSE150327. S3 is restricted to the 4,522 captured epithelial cells in the growth-factor-unsupplemented, epithelial-only baseline of the P1-derived organoid dataset GSE326172 (M-G-, GSM9624532). No immature/adult substitution and no single-cell significance tests are used.

## Reproduce

From the repository root, with R and the packages below:

```sh
bash scripts/download_inputs.sh
bash run_all.sh
```

The processed inputs are large (about 4.7 GiB total, mostly the organoid object). Allow additional temporary disk space and memory. To use an existing copy, set `FCDB_DATA_DIR` to the directory containing the three files named in `scripts/download_inputs.sh`, and run `bash run_all.sh`; verify the checksums in the download script first. Figure code writes PDF and 600-dpi PNG panels to `figures/`, quantification and plot inputs to `tables/`, and inspection / session information to `logs/`. The publicly deposited RDS/H5AD files are not redistributed here.

### Runtime used

R 4.6.2, Seurat 5.5.0, Matrix 1.7.6, ggplot2 4.0.3, patchwork 1.3.2, ragg 1.5.2, and hdf5r. The run records session information. R's default native UWOT UMAP was used with seed 42 for Fig. 4; Fig. S3 retains the original author UMAP coordinates for the selected sample. Small rendering differences can occur across platforms/font installations.

### Input sources and steps

- [Hauser et al. 2020](https://doi.org/10.1016/j.isci.2020.101838), [GSE150327](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150327), processed [embryonic RDS](https://doi.org/10.6084/m9.figshare.13157687) and [postnatal RDS](https://doi.org/10.6084/m9.figshare.13157726).
- [GSE326172](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE326172), [companion analysis and processed cSGO-Epithelial object](https://github.com/yongjunkoh11/chimeric-salivary-gland-organoid). Read raw integer counts from `layers/counts`, not normalized X or imputed layers.
- [Aure et al. 2023](https://doi.org/10.1038/s41467-023-42243-0) informed the marker programs in S2. The reproducible lists used in the figure are explicit in the source.
- `00_reproduce_baseline.R`: Verify n=5,228 and the four native co-detection counts, normalize full RNA libraries and run RPCA/UMAP.
- `01_polish_Fig4_S2.R`: Recreate the finalized developmental panels and S2 marker/module plots.
- `02_inspect_h5ad.R`: Check deposited organoid annotations, conditions and count layer.
- `03_organoid_FigS3.R`: Filter to M-G-, normalize full RNA libraries with Seurat, and render S3 with exact state-level counts and co-detection tables.

Comparison is descriptive: native and organoid data are separate samples, not a stage-matched cohort, and RNA detection does not establish signaling activity or lineage fate.

### Four-panel revision of Figure S3 with CellChat

Run this step separately to keep Figure 4, S2, and the earlier S3 outputs intact.
Install the pinned [CellChat](https://doi.org/10.1038/s41596-024-01045-4) build alongside the packages above:

```r
remotes::install_github("jinworks/CellChat@75253cd0c9e68410e6e721a6d3a0419a1d7e358f", upgrade = "never")
```

```sh
bash run_s3_cellchat.sh
```

This step uses only the verified `cSGO-Epithelial.h5ad` input, located via `FCDB_DATA_DIR` (default: `data`). Outputs are written below `s3_cellchat_output/` with 180-mm vector PDF and 600-dpi PNG, expression/detection tables, full CellChat scores for all tested directions and TGFb pairs, and directed weighted strength for the target pair and pathway. The UMAP shows all 4,522 baseline cells; the 12-gene DotPlot, co-detection and CellChat use the six major author-annotated states (4,438 cells). Trimean is primary, 10% trimmed mean is sensitivity, and spatial information, population-size weighting, and biological-replicate significance claims are not included. Permutation P values describe the within-object inference, not independent biological replication.
