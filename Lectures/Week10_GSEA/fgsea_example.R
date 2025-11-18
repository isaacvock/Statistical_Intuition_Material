### PURPOSE OF THIS SCRIPT
## Showcase how to use fgsea with example data from class

# Load dependencies ------------------------------------------------------------

library(fgsea)
library(readr)
library(dplyr)


# Run fgsea --------------------------------------------------------------------

### Load data
DE_res <- read_csv("https://raw.githubusercontent.com/isaacvock/Statistical_Intuition_Book/refs/heads/main/DEA_table.csv")
gene_sets <- readRDS(url("https://raw.githubusercontent.com/isaacvock/Statistical_Intuition_Book/refs/heads/main/Query_Gene_Sets.rds"))


stat <- DE_res$log2FoldChange
names(stat) <- DE_res$gene_symbol

### Filter out duplicates
stat <- stat[!duplicated(names(stat))] %>%
  sort(decreasing = TRUE)

### Run fgsea
fres <- fgsea(
  gene_sets,
  stat
)
