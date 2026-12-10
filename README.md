# geyser

## Gene Expression displaY of SummarizedExperiment in R

Shiny-based app that uses the [SummarizedExperiment](https://bioconductor.org/packages/release/bioc/html/SummarizedExperiment.html) data structure to flexibly plot gene (or transcript) expression by user-led sample grouping(s).

Solves the problem of  "uh, here is a bunch of RNAseq data and I just want to quickly look at some gene expression patterns across arbitrary sample metadata labels without writing code"

## Install
```
# if needed: install.packages('remotes') 
# latest version
remotes::install_github("davemcg/geyser")
# bioconductor / stable
BiocManager::install("geyser")
```

## Quick Start
Note: Use tiny included SE object just to confirm the app functions for you
```
library(geyser)
load(system.file('extdata/tiny_rse.Rdata', package = 'geyser'))
geyser(tiny_rse,'Test RSE')
```

## Version 1.0 Updates

  - More flexibility for file import
    - Can load RDS files from the GUI
    - Can give a folder when starting to show available RDS files (`geyser()) in a drop down menu
  - More sample filtering options 
  - More color palettes
  - Optional point labeling
  - Custom plot height
  - Can select which rowData slot to plot with (e.g. for RSE with ensembl or gene symbols)
    
## Version 1.6 Update: Use [NCBI RNA-Seq Gene Feature Counts](https://ncbiinsights.ncbi.nlm.nih.gov/2026/10/15/rna-seq-gene-feature-counts/) to make a SE object
```
library(geyser)
GSE99248 <- geo_to_se("GSE99248", assays = "TPM")
geyser::geyser(GSE99248, "NCBI-geyser: GSE99248")
```

## R Pseudocode to turn your count matrix and metadata into a SE object
```
# YOUR METADATA ROWS NEED TO MATCH YOUR COUNT MATRIX COLUMNS
# your_count_matrix is an actual matrix (not a tibble!) with the row.names set to the gene
library(SummarizedExperiment)
rse <- SummarizedExperiment(assays = list(counts = your_count_matrix), colData = your_metadata)
colnames(rse) <- your_metadata$sample_id
```

## Auto Config

You can embed a default configuration directly into your SummarizedExperiment (or SingleCellExperiment) object. 
When users load the .rds file into the geyser app, the tool will automatically read these settings, populate the dropdowns, and pre-filter the data.

```
# 1. Define all available configuration settings
# (all are optional)
default_geyser_config <- list(
  
  # --- Core Plotting Parameters ---
  groupings = c("disease", "treatment"),  # colData column(s) for the x-axis
  feature_col = "row names",              # "row names" or a specific rowData column
  features = c("TYRP1", "OPN1LW"),        # Default features (genes) to plot
  slot = "counts",                        # Assay to plot (e.g., "counts", "logcounts")
  
  # --- Aesthetics ---
  color_by = "tissue",                    # colData column to color points by
  color_palette = "okabe",                # Color palette (e.g., "okabe", "polychrome", "Set1")
  label_by = "sample_id",                 # colData column to label specific points
  
  # --- Custom Toggles  ---
  expression_scale = FALSE,               # Set to FALSE to uncheck 'log2(expression)'
  show_points = FALSE,                    # Set to FALSE to uncheck 'Plot individual points'
  
  # --- Pre-applied Data Filters (Optional) ---
  group_filters = list(                   # Pre-filter specific colData groups
    disease = c("AMD", "Normal") 
  ),
  sample_filter_rows = c(1, 2, 3, 4, 5)   # Pre-select specific row indices in the data table
)

# 2. Embed the configuration list into the metadata
S4Vectors::metadata(rse)$geyser_config <- default_geyser_config

# 3. Save the ready-to-use object
saveRDS(rse, "geyser_ready_dataset.rds")
```

## Version 1.6.0 Change

Now you can directly make "geyser style" boxplots from the command line

```
# using the same `GSE99248` created above
library(ggplot2)
res <- geyser::geyser_boxplot(
    rse = GSE99248,
    features = c("ABCA4"),
    groupings = c("tissue","eye_histological_phenotype"),
    slot = "TPM",
    feature_col = "Symbol",
    color_by = "sex",
    color_palette = "okabe",
    expression_scale = TRUE,
    show_points = TRUE,
    data_source_name = "NCBI, Kim ... Haider, Sci Rep 2018"
)

res$plot
# flip axes and other tweaks
res$plot + 
  coord_flip() + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
  legend.position = "none")
```

## Related tools

The theme between these tools is that they do A LOT OF STUFF. **geyser** just does one thing - shows gene expression across your samples. Which, effectively, means less energy spent trying to figure out how to get started.

 - [iSEE](https://bioconductor.org/packages/release/bioc/html/iSEE.html)
 - [DEVis](https://cran.r-hub.io/web/packages/DEVis/vignettes/DEVis_vignette.html)
 - [omicsViewer](https://bioconductor.org/packages/devel/bioc/vignettes/omicsViewer/inst/doc/quickStart.html#1_Introduction)
