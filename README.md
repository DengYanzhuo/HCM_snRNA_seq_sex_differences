# Single-nucleus profiling of human hypertrophic cardiomyopathy uncovers sex-dimorphic cellular and molecular dysregulation

This repository contains the R scripts for the main and supplementary figures of a study of sex differences in human hypertrophic cardiomyopathy (HCM). The analyses use single-nucleus RNA sequencing (snRNA-seq) data from left ventricular tissue to examine cell-type composition, differential gene expression, pathway enrichment, gene co-expression, and inferred cell–cell communication. Selected findings are evaluated in an independent HCM cohort.

## Data sources

| Dataset or resource | Use in this project |
| --- | --- |
| [SCP1303](https://singlecell.broadinstitute.org/single_cell/study/SCP1303/) · Broad Institute Single Cell Portal | Discovery cohort. The manuscript analyzes 420,693 nuclei from 15 patients with HCM and 16 non-failing controls. |
| [GSE174691](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174691) · NCBI Gene Expression Omnibus | Independent HCM cohort. `Fig.7.R` reads per-sample count matrices, applies quality control, and prepares Seurat objects for the validation analyses. |
| [GWAS Catalog](https://www.ebi.ac.uk/gwas/) and [UniProtKB](https://www.uniprot.org/) | GWAS association records and reviewed human gene-name mappings for the module enrichment analysis in Figure 2. |

The discovery scripts use `HF` for female patients with HCM, `HM` for male patients with HCM, `NF` for female non-failing controls, and `NM` for male non-failing controls.

## Figure scripts

| Script | Analysis |
| --- | --- |
| [`Fig.1.R`](Fig.1.R) | Major cell types, group composition, differential expression, Gene Ontology (GO) enrichment, and gene set enrichment analysis (GSEA). |
| [`Fig.2.R`](Fig.2.R) | Co-expression module associations, enrichment of cell-type-specific differentially expressed genes and GWAS-derived gene sets, and expression of selected module genes. |
| [`Fig.3.R`](Fig.3.R) | Cardiomyocyte subpopulations, metabolic gene set scores, and expression of selected metabolic genes. |
| [`Fig.4.R`](Fig.4.R) | Fibroblast subpopulations, pathway scoring in activated fibroblasts, and expression of remodeling-associated genes. |
| [`Fig.5.R`](Fig.5.R) | Macrophage subpopulations, inflammatory and immune gene set enrichment, pathway scores, and selected gene expression. |
| [`Fig.6.R`](Fig.6.R) | CellChat inference and comparison of cell–cell communication between female and male HCM groups. |
| [`Fig.7.R`](Fig.7.R) | Preparation of the independent cohort and validation analyses in cardiomyocytes, fibroblasts, and macrophages. |
| [`Fig.S1.R`](Fig.S1.R) | GO enrichment of genes unique to each within-sex HCM–control upregulation list, and metabolic scoring with scMetabolism and AUCell. |
| [`Fig.S2.R`](Fig.S2.R) | Weighted gene co-expression network analysis (WGCNA) from sample-level average expression, module visualization, and network export for Cytoscape. |
| [`Fig.S3.R`](Fig.S3.R) | Monocle 2 pseudotime analysis in cardiomyocytes, branch-dependent expression, and GO enrichment. |
| [`Fig.S4.R`](Fig.S4.R) | Sample-level proportions of cardiomyocyte, fibroblast, and macrophage subpopulations. |
| [`Fig.S5.R`](Fig.S5.R) | Additional CellChat interaction and pathway visualizations. |
| [`Fig.S6.R`](Fig.S6.R) | Validation-cohort heatmaps of metabolic genes in cardiomyocytes and inflammatory genes in macrophages. |

## Software

The manuscript reports Seurat 4.3.0, clusterProfiler 4.8.3, AUCell 1.22.0, scMetabolism 0.2.1, WGCNA 1.72-1, Monocle 2.28.0, CellChat 1.6.1, ComplexHeatmap 2.16.0, and ggplot2 3.4.4. The scripts also use packages such as limma, msigdbr, harmony, and GseaVis.

Load the packages required by the panel you are running. Some sections call functions without loading their packages locally. For example, load limma for the AUCell comparisons in `Fig.3.R` and `Fig.4.R`, clusterProfiler and msigdbr for GSEA in `Fig.5.R`, and scMetabolism for the KEGG scoring in `Fig.S1.R`. The Monocle 2 script explicitly requests `igraph` 1.2.11. Cytoscape can be used to visualize the exported WGCNA networks.

## Running the analyses

Run the sections marked with figure panel labels in the scripts, such as `Fig.1A`. The scripts use paths from the original analysis environment. Replace local paths in file reads, `source()` calls, and output commands, and create the corresponding output directories before running a section.

1. **Prepare the discovery Seurat object.** Select the HCM and non-failing samples from SCP1303 and prepare the annotated object expected by the scripts, `seurat_obj_group1.rds`. Preserve the RNA assay, UMAP coordinates, and metadata fields used by the analysis, including `biosample_id`, `sex`, `disease`, and `cell_type_leiden0.6`. The opening section of `Fig.1.R` shows how the script assigns `group1` and the broader `cell_type` labels. Later sections reload the object, so save it with both derived fields before running those sections.
2. **Generate or locate the discovery intermediates.** `Fig.1.R` produces differential expression tables used by `Fig.S1.R`. For `Fig.2.R`, prepare the WGCNA objects using the workflow in `Fig.S2.R`, provide the GWAS Catalog and UniProtKB TSV files, and check that the WGCNA filenames point to the intended network build. The GSEA, subpopulation, and pseudotime sections also read saved intermediates, including per-cell-type GSEA tables, marker CSVs, and Monocle checkpoints.
3. **Run CellChat and the validation workflow.** Run the network construction and export sections of `Fig.6.R` before `Fig.S5.R`, which reads the saved CellChat objects and interaction tables. Run the preparation and annotation sections of `Fig.7.R` before the validation plots and `Fig.S6.R`. `Fig.7.R` expects the GSE174691 count matrices in separate GSM accession directories for `Read10X()` and reads a saved `marker15_3000.csv` during annotation.

Exact figure reproduction requires the analysis-specific input objects, matching intermediate files, and any helper scripts called by the relevant panel. In particular, `Fig.1.R`, `Fig.2.R`, `Fig.6.R`, and `Fig.S5.R` reference custom helpers through external `source()` paths.

## Citation

Deng Y, Liang Z, Ma Z, Liu Y, Sun B. *Single-nucleus profiling of human hypertrophic cardiomyopathy uncovers sex-dimorphic cellular and molecular dysregulation*.

If you reuse the public data, cite the corresponding dataset studies by Chaffin et al. (SCP1303) and Larson et al. (GSE174691).
