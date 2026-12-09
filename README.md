# Differential gene expression: idiopathic pulmonary fibrosis vs. control lung tissue

Part of a structured bioinformatics course. Using public RNA-seq data, this project identifies genes that are up- or down-regulated in idiopathic pulmonary fibrosis (IPF) compared with control lung samples, implementing each step of the analysis in Python.

## Data

- **Source:** NCBI GEO, accession [GSE150910](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150910) – gene-level RNA-seq counts.
- **File:** `GSE150910_gene-level_count_file.csv` (18,838 genes × 288 samples).
- **Samples used:** 103 control and 103 IPF. Samples from chronic hypersensitivity pneumonitis (`chp`, n = 82) were excluded.

## Workflow

1. **Normalisation** – counts per million (CPM).
2. **Filtering** – kept genes with mean CPM ≥ 5 in either group (11,097 genes).
3. **Statistical test** – two-sample Kolmogorov–Smirnov test per gene (control vs. IPF).
4. **Effect size** – log2 fold change of mean CPM (IPF / control, pseudocount = 1).
5. **Multiple-testing correction** – Bonferroni.
6. **DEG selection** – Bonferroni-adjusted p ≤ 0.05 and |log2FC| ≥ 2.
7. **Visualisation** – clustered heatmap of DEGs, expression plots for a selected gene, and a DEG–DEG correlation heatmap.

## Results

- **79 differentially expressed genes** (0.71% of filtered genes): **65 up-regulated** and **14 down-regulated** in IPF.
- Up-regulated genes include extracellular-matrix and fibrosis-related genes such as *COL1A1*, *COL3A1*, *POSTN*, *COMP*, *SPP1* and *CTHRC1*, and the mucin gene *MUC5B*, consistent with known IPF biology.

### Figures

| File | Description |
|---|---|
| `heatmap.pdf` | Clustered heatmap of DEG log2 fold changes across samples |
| `POSTN_expression_bar.pdf` | Mean CPM (± SEM) of *POSTN* in control vs. IPF |
| `POSTN_expression_scatter.pdf` | Per-sample *POSTN* expression |
| `degs_correlation_heatmap.pdf` | Correlation between DEG expression profiles |


## Limitations

- The KS test on CPM values was used for learning purposes. Standard RNA-seq workflows model counts directly with negative-binomial methods such as **DESeq2** or **edgeR** (or PyDESeq2 in Python), with FDR (Benjamini–Hochberg) correction.

## Tools

Python · NumPy · SciPy · Matplotlib · seaborn
