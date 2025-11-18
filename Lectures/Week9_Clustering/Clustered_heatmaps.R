### PURPOSE OF THIS SCRIPT
## Show how to make ggplot heatmaps ordered by k-means clustering

# Load dependencies ------------------------------------------------------------

library(dplyr)
library(ggplot2)
library(DESeq2)
library(RColorBrewer)

### Simulated RNA-seq data with clusters
# Parameters and output named as if this is a time course
# simulation, but this could also be considered any multi-group
# simulation.
simulate_rnaseq_clusters <- function(
    n_genes = 3000,
    ns_genes = 1000,
    n_timepoints = 5,
    n_replicates = 3,
    k = 4,
    total_count = (n_genes + ns_genes)*1000,
    mean_up = 1.5,
    sd_up   = 0.2,
    mean_down = -1.5,
    sd_down   = 0.2,
    no_change_range = c(-0.2, 0.2),
    logit_normal_mean = -11.5,
    logit_normal_sd   = 1.25,
    disp = 0.1,
    random_seed = NULL
) {

  if(!is.null(random_seed)){
    set.seed(random_seed)
  }

  # -- 1) Validate inputs --
  max_clusters <- 3^(n_timepoints - 1)
  if(k > max_clusters) {
    stop(paste("k cannot exceed 3^(n_timepoints - 1) =", max_clusters))
  }

  # -- 2) Enumerate all possible up/down/no-change patterns for T-1 intervals --
  #    Each time point (2..T) can be: -1 => down, 0 => no-change, +1 => up
  all_patterns <- expand.grid(rep(list(c(-1, 0, 1)), n_timepoints - 1))
  # all_patterns is a data.frame with each row = pattern for T-1 steps.
  # Number of rows = 3^(T-1)

  # -- 3) Select exactly k patterns out of the possible ones --
  #    We'll choose them randomly (you could also choose systematically).
  chosen_idx <- sample(seq_len(nrow(all_patterns)), size = k, replace = FALSE)
  chosen_patterns <- all_patterns[chosen_idx, , drop = FALSE]
  # chosen_patterns is now k x (T-1)

  rownames(chosen_patterns) <- paste0("Cluster", 1:nrow(chosen_patterns))

  # -- 4) Assign each gene to one of the k patterns (clusters) --
  #    We'll distribute genes as evenly as possible among the k clusters
  cluster_assignments <- sample(rep(seq_len(k), length.out = n_genes))


  # -- 5) For each cluster, generate a "true" log2 fold-change profile
  #    For time point 1, the L2FC = 0 by definition (baseline).
  #    For time points 2..T, we sample from:
  #       - no-change: Uniform in no_change_range
  #       - up:   Normal(mean_up,   sd_up)
  #       - down: Normal(mean_down, sd_down)

  # We'll store an n_genes x n_timepoints matrix of L2FC.
  L2FC_matrix <- matrix(0, nrow = n_genes + ns_genes, ncol = n_timepoints)

  for(cl in seq_len(k)) {
    # Indices of genes in this cluster
    genes_in_cluster <- which(cluster_assignments == cl)

    # Pattern for cluster cl
    # pattern_values are in {-1, 0, +1} for T-1 timepoints
    pattern_values <- as.numeric(chosen_patterns[cl, ])

    # For each timepoint after the first, sample the actual L2FC
    # depending on whether pattern_values[t] = -1, 0, or +1.
    for(t in 2:n_timepoints) {
      # index in pattern_values is t-1
      pat_val <- pattern_values[t-1]
      if(pat_val == 0) {
        # No-change
        L2FC_matrix[genes_in_cluster, t] <-
          runif(length(genes_in_cluster),
                min = no_change_range[1],
                max = no_change_range[2])
      } else if(pat_val == 1) {
        # Up
        L2FC_matrix[genes_in_cluster, t] <-
          rnorm(length(genes_in_cluster), mean = mean_up, sd = sd_up)
      } else if(pat_val == -1) {
        # Down
        L2FC_matrix[genes_in_cluster, t] <-
          rnorm(length(genes_in_cluster), mean = mean_down, sd = sd_down)
      }
    }
  }

  # -- 6) Draw baseline expression fractions for each gene from a logit-Normal --
  #    1) Draw Z ~ Normal(logit_normal_mean, logit_normal_sd)
  #    2) Transform via inverse-logit => p = exp(Z)/(1+exp(Z))
  #    3) Normalize across all genes so sum(p) = 1


  zvals <- c(rnorm(n_genes, mean = logit_normal_mean, sd = logit_normal_sd),
             rnorm(ns_genes, mean = logit_normal_mean - 1, sd = logit_normal_sd))
  inv_logit <- function(z) { exp(z) / (1 + exp(z)) }
  baseline_fracs_unnorm <- inv_logit(zvals)
  baseline_fracs <- baseline_fracs_unnorm / sum(baseline_fracs_unnorm)



  # -- 7) For each time point, convert L2FC -> fold change, scale baseline fractions,
  #    then re-normalize so the total across genes sums to 1, ensuring the total read count
  #    is ~ total_count in expectation.

  # We'll create a matrix of mean fractions at each time point:
  # mean_fracs[g, t] = fraction for gene g, time t
  # step a) multiply baseline_fracs by 2^( L2FC_matrix[g, t] )
  fc_matrix <- 2^L2FC_matrix
  frac_matrix <- matrix(NA, nrow = n_genes + ns_genes, ncol = n_timepoints)

  for(t in seq_len(n_timepoints)) {
    scaled <- baseline_fracs * fc_matrix[, t]
    frac_matrix[, t] <- scaled / sum(scaled)
  }

  # -- 8) Now simulate read counts from negative binomial,
  #    for each time point t, replicate r, gene g.
  #    NB parameterization: rnbinom(n, size, mu)
  #      with size = 1/disp => variance = mu + disp * mu^2
  size_param <- 1 / disp

  # Create a matrix of final counts:
  # rows = genes, columns = T * R
  counts_mat <- matrix(0, nrow = n_genes + ns_genes, ncol = n_timepoints * n_replicates)

  colnames_list <- c()
  timepoint_list <- c()
  for(t in seq_len(n_timepoints)) {
    for(r in seq_len(n_replicates)) {
      # Column index
      col_idx <- (t - 1) * n_replicates + r
      # mean counts for each gene
      mu_g <- frac_matrix[, t] * total_count

      # sample from NB
      counts_mat[, col_idx] <- rnbinom(n_genes + ns_genes, size = size_param, mu = mu_g)

      colnames_list[col_idx] <- paste0("T", t, "_Rep", r)
      timepoint_list[col_idx] <- paste0("T", t)
    }
  }

  # Final formatting
  rownames(counts_mat) <- c(paste0("Gene", seq_len(n_genes)),
                            paste0("SpikeGene", seq_len(ns_genes)))
  colnames(counts_mat) <- colnames_list



  metadf <- data.frame(
    timepoint = factor(timepoint_list)
  )
  rownames(metadf) <- colnames_list



  # Return the matrix of counts and some metadata if desired
  return(list(
    counts         = counts_mat,
    clusters = cluster_assignments,
    L2FCs           = L2FC_matrix,
    patterns = chosen_patterns,
    metadata_df = metadf
  ))
}


# Cluster by L2FC's and make clustered heatmap ---------------------------------



##### Generate L2FC matrix #####


simdata <- simulate_rnaseq_clusters()

### Spike-in normalize
dds <- DESeqDataSetFromMatrix(
  countData = simdata$counts[grepl("Spike", rownames(simdata$counts)),],
  colData = simdata$metadata_df,
  design = ~timepoint-1
)

dds <- DESeq(dds)

spike_sf <- sizeFactors(dds)


### Analyze data
dds <- DESeqDataSetFromMatrix(
  countData = simdata$counts[!grepl("Spike", rownames(simdata$counts)),],
  colData = simdata$metadata_df,
  design = ~timepoint-1
)

sizeFactors(dds) <- spike_sf

dds <- DESeq(dds)

resultsNames(dds)

resT2 <- results(dds, contrast = list("timepointT2", "timepointT1")) %>%
  dplyr::as_tibble() %>%
  dplyr::select(log2FoldChange) %>%
  dplyr::rename(T2_vs_T1 = log2FoldChange)
resT3 <- results(dds, contrast = list("timepointT3", "timepointT1")) %>%
  dplyr::as_tibble() %>%
  dplyr::select(log2FoldChange) %>%
  dplyr::rename(T3_vs_T1 = log2FoldChange)
resT4 <- results(dds, contrast = list("timepointT4", "timepointT1")) %>%
  dplyr::as_tibble() %>%
  dplyr::select(log2FoldChange) %>%
  dplyr::rename(T4_vs_T1 = log2FoldChange)
resT5 <- results(dds, contrast = list("timepointT5", "timepointT1")) %>%
  dplyr::as_tibble() %>%
  dplyr::select(log2FoldChange) %>%
  dplyr::rename(T5_vs_T1 = log2FoldChange)


all_L2FC <- bind_cols(
  list(
    resT2,
    resT3,
    resT4,
    resT5
  )
)

all_L2FC


##### Make clustered heatmap #####

kfit4 <- kmeans(all_L2FC, 4, 100, 1000)

k4p <- all_L2FC %>%
  mutate(
    cluster = kfit4$cluster,
    Gene = 1:(dplyr::n())
  ) %>%
  tidyr::pivot_longer(
    cols = -c(cluster, Gene),
    values_to = "L2FC",
    names_to = "comparison"
  ) %>%
  arrange(cluster) %>%
  mutate(Gene = factor(Gene, levels = unique(Gene))) %>%
  ggplot(
    aes(x = comparison,
        y = Gene,
        fill = L2FC)
  ) +
  geom_tile() +
  theme_classic() +
  xlab("Comparison") +
  ylab("Gene") +
  geom_tile() +
  theme_classic() +
  scale_fill_gradientn(colours = colorRampPalette(rev(brewer.pal(n = 7, name =
                                                                   "RdYlBu")))(100)) +
  theme(axis.text.y=element_blank(),
        axis.ticks.y=element_blank())


