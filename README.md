# CRC-Bcell-Spatial-MultiOmics

Analysis scripts supporting a submitted multi-omics study (currently under peer review) investigating B-cell and plasma-cell remodeling, humoral isotype dynamics, and organ-specific tumor microenvironments in human colorectal cancer (CRC).

> **Note on Manuscript Status:** The accompanying manuscript is currently under peer review (*Journal of Translational Medicine*). Detailed clinical results, figures, and formal citation details will be added here upon publication. No restricted patient-level raw data or unpublished experimental tables are included in this repository.

---

## Analytical Scope

This repository contains the modular R and Python analysis code integrating publicly available somatic genomics, bulk transcriptomics, pan-site single-cell RNA-seq, spatial transcriptomics, subcellular spatial imaging, and proteogenomic cohorts:

- **Somatic Genomics & Bulk Transcriptomics**: Co-mutation profiling (`maftools`), differential expression (`limma`), consensus molecular subtyping (`CMScaller`), microenvironment scoring (`IOBR`), and regularized survival modeling (`glmnet`, `survival`, `timeROC`).
- **Pan-Site Single-Cell Integration**: Harmonized analysis of normal mucosa, primary CRC, lymph node metastasis, and liver metastasis compartments with dedicated B-cell and plasma-cell subclustering (`Seurat`, `harmony`, `hdWGCNA`, `CytoTRACE2`, `monocle`, `decoupleR`, `CellChat`, `CopyKAT`, `Scissor`, `BayesPrism`).
- **Spatial Transcriptomics & Subcellular Imaging**: Multi-view spatial neighborhood modeling (`mistyR`), spatial domain clustering (`Banksy`), optimal-transport spatial cell-cell communication (`COMMOT`) across 10x Visium slides, and cellular neighborhood enrichment analysis in NanoString CosMx SMI.
- **Proteogenomic & External Cohort Validation**: Paired CPTAC-COAD proteomics analysis, Human Protein Atlas reference profiling, and independent external survival/immunotherapy cohort validation.

---

## Repository Structure

```text
CRC-Bcell-Spatial-MultiOmics/
├── config/
│   └── palette.R                               # Shared study color palettes
├── R/
│   ├── 01_tcga_comutation_limma_deg.R          # TCGA-COAD/READ somatic co-mutation & limma DEG analysis
│   ├── 02_genomic_multisite_atlas.R            # Pan-site CRC atlas & humoral isotype profiling
│   ├── 03_bplasma_hdwgcna_scissor_bayesprism.R # B/plasma co-expression (hdWGCNA), Scissor & BayesPrism
│   ├── 04_taab_igg_function_cellchat.R         # Activated B / plasma functional profiling & CellChat
│   ├── 05_malignant_cnv_scissor.R              # Epithelial CopyKAT CNV & survival-linked Scissor mapping
│   ├── 06_organ_tf_regulon_csi_rss.R           # Organ-specific TF regulon activity (decoupleR)
│   ├── 07_bplasma_trajectory_cytotrace2.R      # B-to-plasma differentiation trajectory & CytoTRACE2
│   ├── 08_metastatic_organ_gsva_gsea.R         # Metastatic site pathway enrichment (GSVA / GSEA)
│   ├── 09_nichenet_visium_spatial_tls.R        # NicheNet ligand-receptor activity & Visium spatial TLS
│   ├── 10_cosmx_cellular_neighborhoods.R       # Subcellular CosMx cellular neighborhood enrichment
│   ├── 11_clinical_prognostic_timeroc.R        # Regularized Cox prognostic signature & external timeROC
│   └── 12_subtyping_iobr_misty_validation.R    # CMScaller/iCMS, IOBR deconvolution & multi-slide MISTy
└── python/
    ├── 01_extract_multisite_bplasma_atlas.py   # Subsetting B/plasma lineages from pan-site AnnData atlas
    ├── 02_visium_commot_spatial_signaling.py   # Paired Visium primary–liver metastasis COMMOT analysis
    └── 03_cptac_proteomics_hpa_validation.py   # CPTAC-COAD paired proteomics & HPA validation
```

---

## Public Data Sources

All scripts operate exclusively on publicly accessible reference cohorts:

| Modality | Public Sources / Accessions |
| :--- | :--- |
| **Bulk Genomics & Transcriptomics** | TCGA-COAD/READ (GDC / PanCanAtlas), GSE39582, GSE44076, GSE41258, IMvigor210 |
| **Single-Cell RNA-seq** | Public pan-site human CRC single-cell reference cohorts |
| **Spatial Transcriptomics & Imaging** | 10x Visium CRC & paired primary–liver metastases (`GSE267401`), NanoString CosMx SMI (`GSE303070`) |
| **Proteomics & Reference Pathology** | CPTAC-COAD proteomics, Human Protein Atlas (HPA) |

---

## Software Requirements

- **R (>= 4.3)**: `Seurat`, `harmony`, `data.table`, `dplyr`, `ggplot2`, `patchwork`, `ComplexHeatmap`, `maftools`, `limma`, `UCell`, `hdWGCNA`, `Scissor`, `BayesPrism`, `CellChat`, `copykat`, `decoupleR`, `CytoTRACE2`, `monocle`, `GSVA`, `clusterProfiler`, `nichenetr`, `mistyR`, `CMScaller`, `IOBR`, `survival`, `survminer`, `glmnet`, `timeROC`, `plot1cell`, `Nebulosa`, `scRNAtoolVis`, `ClusterGVis`, `GseaVis`.
- **Python (>= 3.10)**: `anndata`, `scanpy`, `squidpy`, `commot`, `numpy`, `pandas`, `scipy`, `matplotlib`, `seaborn`.

## Usage

Download the public input cohorts into `./data/` (or override `PROJECT_DIR` and `OUT_DIR` via environment variables) and run individual modules sequentially:

```bash
export PROJECT_DIR="$(pwd)"
export OUT_DIR="$(pwd)/results"

python3 python/01_extract_multisite_bplasma_atlas.py
Rscript R/01_tcga_comutation_limma_deg.R
Rscript R/12_subtyping_iobr_misty_validation.R
python3 python/02_visium_commot_spatial_signaling.py
```

---

## License

Released under the [MIT License](LICENSE).
