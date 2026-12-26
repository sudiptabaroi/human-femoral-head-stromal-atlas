# Environment record: trajectory steps (05b, 05c, 05e, 05f, 05h)

These steps ran on a home Linux server (Ubuntu Server 26.04, 4 cores, 11 GB RAM) in a conda environment named `sctraj`. The desktop steps (01–05a, 05d, 05g) used the R and Seurat versions listed in each script's session.

## Key package versions

| Package | Version |
|---|---|
| R | 4.4.3 |
| slingshot | 2.14.0 |
| tradeSeq | 1.20.0 |
| CytoTRACE2 | 1.1.0 (GitHub `digitalcytometry/cytotrace2`, subdirectory `cytotrace2_r`, commit 33b9c6b) |
| BiocParallel | 1.40.0 |
| SingleCellExperiment | 1.28.0 |
| Matrix | 1.7-6 |
| Seurat / SeuratObject | 5.5.1 / 5.4.0 (installed, not used by these scripts) |

## Rebuilding

`sctraj_environment.yml` lists the packages requested from conda-forge / bioconda (`conda env export --from-history`). On its own it does **not** rebuild the environment exactly:

- it does not pin versions (use the table above);
- CytoTRACE2 was installed from GitHub (commit above), with its dependencies HiClimR, Rfast and doParallel from conda-forge;
- the conda build of lme4 crashed R when fitting mixed models, so lme4 was rebuilt from source at the same version and pinned together with Matrix.

## Notes

- Loading CytoTRACE2 attaches plyr after dplyr, so unqualified `summarise()`, `mutate()` and `count()` use the plyr versions. The scripts use base R or `dplyr::` explicitly.
- CytoTRACE2 on 15,011 cells needed about 8 GB of memory even in chunks of 4,000 cells on one core.
