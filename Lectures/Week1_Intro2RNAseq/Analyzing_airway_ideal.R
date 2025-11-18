

##### Load and if necessary, install packages #####

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")


if (!require("airway", quietly = TRUE))
  BiocManager::install("airway")


if (!require("DESeq2", quietly = TRUE))
  BiocManager::install("DESeq2")


if (!require("ideal", quietly = TRUE))
  BiocManager::install("ideal")

if (!require("dplyr", quietly = TRUE))
  install.packages("dplyr")


##### Run DESeq2 #####

# Loads dataset
data(airway)


# Create DESeqDataObject
dds <- DESeqDataSetFromMatrix(
  countData = round(assays(airway)$counts),
  colData = colData(airway),
  design = ~ dex
)

dds <- DESeq(dds)
resultsNames(dds)
res <- results(dds, name = "dex_untrt_vs_trt")

### Test out ideal
anndata_df <- as.data.frame(rowData(airway)) %>%
  dplyr::select(gene_name, symbol)

anndata_df$gene_id <- rownames(anndata_df)

res$symbol <- anndata_df$symbol

ideal(dds_obj = dds,
      annotation_obj = anndata_df %>%
        dplyr::select(gene_id, gene_name))
