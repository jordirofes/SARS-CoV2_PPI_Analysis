# SARS-CoV-2 PPI Analysis

Analysis code for a proteomics study of **Calu-3 and Vero E6 cells infected with SARS-CoV-2**, built around the R package NetCoDA for network-based analysis of coordinated protein changes.

The repository accompanies a manuscript/preprint that is currently **in preparation**. The scripts cover:

- preprocessing and batch correction of the quantitative proteomics data;
- differential expression analysis with `limma` (full model and cell-line-specific Calu-3 / Vero E6 models);
- univariate functional enrichment (ORA and GSEA, GO and KEGG) for comparison with network results;
- network distance scores (fold-change difference, equal-sign agreement and correlation) measured along protein–protein interaction (PPI) network distances and compared against random expectation;
- PPI network module analysis with NetCoDA (Infomaps, Leiden and stochastic block model clustering), including module-level enrichment and GO simplification.

## Data availability

The input data required to run the analysis are deposited in a **restricted Zenodo record** and will be made public when the preprint is released (DOI and citation will be added here).

The Zenodo record includes the proteomics workbook and sample metadata, the pre-processed PPI databases, and the intermediate files needed by the later scripts. Only the analysis scripts are tracked in this GitHub repository; generated outputs, large `.rds` objects, the SBM cluster tables and similar derived files are produced by the scripts (or provided through Zenodo) and are intentionally not versioned here.

Some scripts expect the downloaded data to be placed in the repository root using the paths below:

```text
SARS-CoV2_PPI_Analysis/
├── Scripts_Paper/              # R Markdown analysis scripts
├── SBM_Python/                 # Python notebook for SBM clustering
├── DB_Parsers/                 # optional scripts to rebuild PPI databases
├── SARS_CoV_PPI_Analysis/      # analysis outputs (created/used by the scripts)
├── Paper_Figures/              # figure outputs (created/used by the scripts)
└── Processed_DBs/              # processed PPI edge lists (from Zenodo, not in repo)
```

## Repository contents

```text
.
├── DB_Parsers/
│   ├── BioGrid/BioGridParse.R
│   ├── IntActDB/IntAct_Parse.R
│   ├── InteractomeDBs/parse_interactome_db.Rmd
│   └── STRING_DATABASE/Parse_Protein_Links_DB_last_version.Rmd
├── Scripts_Paper/
│   ├── Data_Preprocessing.Rmd
│   ├── Univariate_Enrichment_Analysis.Rmd
│   ├── Network_Distances_Script.Rmd
│   ├── Database_comparison.Rmd
│   └── Sars_CoV_PPI_Analysis.Rmd
├── SBM_Python/
│   ├── SBM_Python.ipynb
│   └── sbm_cluster_sars_string_700_v120*.csv   # produced by the notebook
├── SARS_CoV_PPI_Analysis/      # output directory
├── Paper_Figures/              # output directory
└── README.md
```

## Analysis workflow

The scripts are numbered below in the recommended execution order. Paths are written relative to the `Scripts_Paper/` directory, as expected when knitting the `.Rmd` files from there.

### 1. `Scripts_Paper/Data_Preprocessing.Rmd`

Loads the proteomics matrix (`Proteins_ContRemoved_ProteinGrouping.xlsx`) and metadata (`Sars_CoV_metadata.csv`), then:

1. removes POOL samples, converts zeros to `NA` and log2-transforms intensities;
2. removes proteins with missing values and corrects batch effects with `sva::ComBat`;
3. median-centres samples;
4. parses UniProt accessions and species, retains human proteins and maps them to Ensembl/Entrez annotations;
5. fits `limma` models:
   - separate Calu-3 and Vero E6 models (`~ infected + time + infected:time`);
6. outputs the results into RDS objects

All differential-expression tables are stored in the `rowData` of the resulting `SummarizedExperiment` objects.

### 2. `Scripts_Paper/Univariate_Enrichment_Analysis.Rmd`

Runs standard univariate enrichment analyses on the `limma` results, using the STRING v12.0 (score ≥ 700) detected-protein network as the background universe:

- **ORA** on proteins with adjusted p-value ≤ 0.05: `clusterProfiler::enrichGO` (GO Biological Process and all ontologies) and KEGG enrichment, with and without restricting the universe to detected proteins;
- **GSEA** on log fold-changes: `gseGO` (BP and all ontologies) and KEGG `GSEA`;

### 3. `Scripts_Paper/Network_Distances_Script.Rmd`

Parameterised helper script that computes the NetCoDA network distance scores. It is usually called by `Database_comparison.Rmd` via `rmarkdown::render()`, but can be run directly with custom `params`.

For each requested contrast it calculates:

- **Fold-change difference** – mean absolute difference in log2 fold-changes between protein pairs at PPI distance *d*;
- **Equal sign** – fraction of protein pairs at distance *d* whose fold-changes have the same sign;
- **Correlation** – mean absolute Pearson correlation of protein abundance profiles for pairs at distance *d* (grouped by cell line);
- a **random expectation** obtained by repeatedly sampling random protein pairs (`nrep`, default 1000; `max_dist`, default 6; seed 123).

For each distance it reports empirical and normal-approximation p-values, writes significance tables and saves figures. Computed distance tables are cached as `.rds` files in the output directory and reused on subsequent runs. The script saves `merged_signif_results_calu.rds` in the `output_dir`; rendered plots are written to `plot_output_dir`.

### 4. `Scripts_Paper/Database_comparison.Rmd`

Applies the network distance analysis across multiple PPI databases (e.g. HuRI/HI-II-14/HI-Union, IntAct v2.0 unfiltered and score > 50/70, BioGRID 5.0.259, STRING v12.0 at combined scores > 400/700/900, and others available in `Processed_DBs/`). It:

- builds and filters the PPI graphs and computes database coverage of the quantified proteome;
- renders `Network_Distances_Script.Rmd` for each database, first for Vero E6 and then for Calu-3 contrasts;
- compares experimental versus random distance-score curves per distance;
- exports database comparison figures and supplementary Excel workbooks with the significant distance results.

### 5. `Scripts_Paper/Sars_CoV_PPI_Analysis.Rmd`

The main analysis and figure-generation script. It uses the processed data, STRING700 v12.0 network and NetCoDA objects to:

- produce protein-level figures (volcano plots of significant proteins, SARS-CoV-2 protein boxplots, interferon-response heatmaps, cell-death/apoptosis violin plots);
- build the STRING700 protein network and run clustering with **InfomapsWeb**, **Leiden** and **SBM** (the SBM memberships are read from the Python notebook output);
- compute network distance enrichment for modules and GO enrichment per module, including module-distance tests against random expectation;
- simplify enriched GO terms (`simplify_go_results`) and summarise module results;
- compare module/cluster sizes and GO enrichment proportions across the three clustering methods, and compare network-based results with univariate ORA/GSEA results;
- write figures to `Paper_Figures/` and result workbooks such as `GO_summary_results.xlsx` to `SARS_CoV_PPI_Analysis/string700_results/`.

Figure sections are labelled in the script headings (e.g. Supp. Figure 3 for cluster-size comparisons, Supp. Figure 4 for the differential-expression volcano plot, Figure 5A/5B for protein-level plots, Figure 3 for largest-cluster enrichments and Figure 4.2 for module/GO summaries). Figure numbering may be updated as the manuscript evolves.

## Optional: rebuilding nSBM results `SBM_Python/SBM_Python.ipynb`

The nSBM clustering is available in the Zenodo and running this script is not necessary to replicate the analysis results. It can be downloaded and added to the `SBM_Python/` folder or the path changed in the script.
The python notebook performs stochastic block model clustering of the STRING700 v12.0 network which requires a functional graphtool package python enviroment (see https://graph-tool.skewed.de/). The notebook workflow is the following:

- reads the processed proteomics matrix (`SARS_CoV_PPI_Analysis/sars_data_proc.csv`) and STRING700 edge list (`Processed_DBs/parsed_string_human_700_v120.txt`);
- restricts the network to detected proteins and keeps the largest connected component;
- fits a **nested stochastic block model** with `graph-tool` (`minimize_nested_blockmodel_dl`), repeating 500 times and selecting the minimum description length (MDL) solution;
- writes cluster membership tables (`sbm_cluster_sars_string_700_v120*.csv` at the top hierarchical level and lower levels) that are consumed by `Sars_CoV_PPI_Analysis.Rmd`.

## Optional: rebuilding PPI databases (`DB_Parsers/`)

These scripts are **optional** and are not required for the main workflow, because the pre-processed edge lists are distributed with the Zenodo record. They document how the PPI databases were built from raw public releases:

- `BioGrid/BioGridParse.R` – filters human BioGRID interactions (v5.0.259), maps Entrez IDs to UniProt and writes an undirected deduplicated edge list;
- `IntActDB/IntAct_Parse.R` – filters human IntAct interactions and writes unfiltered and score-filtered (≥ 0.5, ≥ 0.7) edge lists;
- `InteractomeDBs/parse_interactome_db.Rmd` – maps HuRI/HI interactome Ensembl IDs to UniProt;
- `STRING_DATABASE/Parse_Protein_Links_DB_last_version.Rmd` – parses STRING v12.0 human links and maps STRING protein IDs to UniProt.

These scripts contain local absolute paths and expect the raw database downloads to be placed alongside them. See the `params` block in each file for the expected input names.

## Requirements

The analyses were developed in R with the following packages (install from CRAN/Bioconductor as appropriate):

- **Core analysis:** `limma`, `sva`, `SummarizedExperiment`, `AnnotationDbi`, `org.Hs.eg.db`, `matrixStats`, `NetCoDA`
- **Network analysis:** `igraph`, `ggraph`, `GOSemSim`, `GO.db`
- **Enrichment:** `clusterProfiler`, `enrichplot`, `gprofiler2`, `KEGGREST`, `qpdf`
- **Visualisation/utilities:** `ggplot2`, `patchwork`, `ggpubr`, `cowplot`, `ggrepel`, `ggh4x`, `forcats`, `dplyr`, `reshape2`, `RColorBrewer`, `paletteer`, `readr`, `openxlsx`, `knitr`, `VennDiagram`, `testthat`, `reticulate`

The SBM notebook requires Python 3 with `graph-tool`, `numpy`, and `pandas` (the notebook was run with Python 3.10).

## Running the scripts

1. Download the Zenodo data and place the files according to the layout described above (or edit the paths in the script `params`/variables).
2. Open and knit the `.Rmd` scripts from `Scripts_Paper/` in the order listed above (e.g. `rmarkdown::render("Data_Preprocessing.Rmd")`), working from the `Scripts_Paper/` directory so that relative paths resolve.
3. The analysis uses fixed random seeds where relevant (e.g. 123 for distance-score permutations and SBM, 1234 for network layouts); results may still vary slightly with package versions.

## License

The code in this repository is released under the **Creative Commons Attribution 4.0 International (CC-BY 4.0)** license. The data deposited on Zenodo are governed by the terms of that record.

## Citation

The manuscript/preprint describing this work is in preparation; citation and Zenodo DOI will be added once available. Please cite the associated publication if you use this code or data.

