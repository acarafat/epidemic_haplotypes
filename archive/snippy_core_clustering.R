library(pegas)
library(ape)
library(coala)
library(ggplot2)
library(pheatmap)
library(purrr)
library(tidyr)


gubbins_aln <- read.dna("data/gubbins/gubbins_out.filtered_polymorphic_sites.fasta", format='fasta')
dist_mat <- dist.dna(gubbins_aln, model = "N", pairwise.deletion = TRUE, as.matrix = TRUE)


# Extract lower triangle (unique sample pairs, no self-distances)
dist_values <- dist_mat[lower.tri(dist_mat)]

# Put into a data frame
dist_df <- data.frame(SNP_differences = dist_values)

# Plot histogram of SNP differences
ggplot(dist_df, aes(x = SNP_differences)) +
  geom_histogram(binwidth = 1, fill = "skyblue", color = "black") +
  labs(title = "Distribution of Pairwise SNP Differences",
       x = "SNP Differences",
       y = "Count of Strain Pairs") +
  xlim(0, 50) +
  theme_minimal()


hc <- hclust(as.dist(dist_mat), method = "single")
clusters <- cutree(hc, h = 50)


annotation <- data.frame(Cluster = factor(clusters))

rownames(annotation) <- names(clusters)


pheatmap(dist_mat,
         clustering_distance_rows = as.dist(dist_mat),
         clustering_distance_cols = as.dist(dist_mat),
         clustering_method = "single",
         annotation_row = annotation,
         annotation_col = annotation,
         show_rownames = FALSE,
         show_colnames = FALSE,
         color = colorRampPalette(c("purple", "navy"))(65),
         main = "SNP Distance Heatmap with Cluster Colors")

# Haplotype distribution
hist(clusters)

# Tabulate cluster sizes
cluster_counts <- as.data.frame(table(clusters))
colnames(cluster_counts) <- c("Cluster", "Count")
cluster_counts$freq <- cluster_counts$Count / sum(cluster_counts$Count)


# Plot frequency distribution
ggplot(cluster_counts, aes(x = Cluster, y = freq, fill = Cluster)) +
  geom_bar(stat = "identity", color = "black") +
  labs(title = "Frequency Distribution of Clusters",
       x = "Cluster",
       y = "Number of Strains") +
  theme_minimal() +
  theme(legend.position = "none")


#-------------
# Simulation #
#-------------
Ne <- 100000
mu <- 9.1235e-7
L  <- 25176 # based on genome data
L <- 2000 # based on 4-gene CHR
R  <- 100 

total_samples <- sum(cluster_counts$Count) 
total_samples <- 507 # 4-gene based 507
total_samples <- 249 # Genome dataset 249


# For haploids, theta = 2 * Ne * mu * L (coala/ms scaling expects a locus-wide theta)
theta <- 2 * Ne * mu * L

model <- coala::coal_model(
  sample_size = total_samples, # sample size
  loci_length = L,
  ploidy = 1,
  loci_number = 1 # One locus per haplotype
) +
  #coala::feat_mutation(rate = theta, model = "HKY", tstv_ratio = 5.972, base_frequencies = c(0.117, 0.393, 0.37, 0.12) ) + # Mutation rate per site per generation
  coala::feat_mutation(rate = theta, model = "IFS" ) + # Mutation rate per site per generation
  coala::feat_recombination(rate = rho) + # Recombination rate per site per generation
  coala::sumstat_seg_sites(name = "seg_sites")


# Store simulated haplotype frequencies
simulated_most_frequent_hap_freqs <- numeric(R)
simulated_num_unique_haplotypes <- numeric(R)


haplotype_dist <- list()

# Loop for simulations
for (i in 1:R) {
  print(i)
  sim_data <- suppressWarnings(simulate(model))
  
  # Accessing the segregating sites data from the output list
  # It will be under the name you gave in sumstat_seg_sites, which is "seg_sites".
  # sim_data$seg_sites will be a list, where each element corresponds to a locus.
  # Since loci_number = 1, we access sim_data$seg_sites[[1]]
  sim_seg_sites_matrix <- sim_data$seg_sites[[1]]
  
  # Check if segregating sites matrix exists and has columns (i.e., actual SNPs)
  if (!is.null(sim_seg_sites_matrix) && ncol(sim_seg_sites_matrix) > 0) {
    # Combine the segregating sites (0s and 1s) into unique haplotype strings
    sim_haplotypes <- apply(sim_seg_sites_matrix, 1, paste, collapse = "")
    
    # Manhattan distance on 0/1 encodings equals SNP count (Hamming)
    hap_mat <- do.call(rbind, strsplit(sim_haplotypes, split = ""))
    hap_mat <- apply(hap_mat, 2, as.integer)
    dmat <- dist(hap_mat, method = "manhattan")
    hc <- hclust(as.dist(dmat), method = "single")
    cl <- cutree(hc, h = 1)
    cs <- sort(table(cl), decreasing = TRUE)
    
    haplotype_dist[[i]] <- cs
  }
}

# Output
hist(haplotype_dist[[4]])



# --- Statistical Testing (Permutation Test / Monte Carlo P-value) ---

# Test for the most frequent haplotype
observed_max_freq <- observed_haplotype_data$frequency[1] # Frequency of your most frequent haplotype
observed_max_SYM_freq <- observed_SYM_haplotype_data$frequency[1] # Frequency of your most frequent haplotype

p_value_max_freq <- sum(simulated_most_frequent_hap_freqs >= observed_max_freq) / num_simulations

cat("\nObserved most frequent haplotype frequency:", observed_max_freq, "\n")
cat("P-value for observed most frequent haplotype being significantly high:", p_value_max_freq, "\n")


# Or for the overall number of unique haplotypes
observed_num_unique <- nrow(observed_haplotype_data)
observed_num_SYM_unique <- nrow(observed_SYM_haplotype_data)
p_value_num_unique <- sum(simulated_num_unique_haplotypes <= observed_num_unique) / num_simulations
p_value_SYM_num_unique <- sum(simulated_num_unique_haplotypes <= observed_num_SYM_unique) / num_simulations
cat("Observed number of unique haplotypes:", observed_num_unique, "\n")
cat("P-value for observed number of unique haplotypes being significantly low:", p_value_num_unique, "\n")


# ---  Visualization ---
# Distribution of most frequent haplotype frequencies under neutrality

#png("dist_frequent_haplotype.png")
hist(simulated_most_frequent_hap_freqs,
     main = "Distribution of Most Frequent Haplotype Frequencies (Neutral Model)",
     xlab = "Most Frequent Haplotype Frequency",
     breaks = 30, col = "lightblue", border = "black",
     xlim = c(0, 1)
)
abline(v = observed_max_freq, col = "red", lwd = 2, lty = 2)
abline(v = observed_max_SYM_freq, col = "green", lwd = 2, lty = 2)
text(x = observed_max_freq, y = 25 * 0.9,
     labels = paste("K1_R1_I1_G1 =", round(observed_max_freq, 3)), col = "red", pos = 4) 
text(x = observed_max_SYM_freq, y = 25 * 0.9,
     labels = paste("D53_A9_L7_Z3 =", round(observed_max_SYM_freq, 3)), col = "green", pos = 4)
#dev.off()

# Distribution of number of unique haplotypes under neutrality
#png("dist_unique_haplotype.png")
hist(simulated_num_unique_haplotypes,
     main = "Distribution of Number of Unique Haplotypes (Neutral Model)",
     xlab = "Number of Unique Haplotypes",
     xlim = c(0, 500),
     breaks = 30, col = "lightgreen", border = "black"
)
abline(v = observed_num_unique, col = "red", lwd = 2, lty = 2)
abline(v = observed_num_SYM_unique, col = "purple", lwd = 2, lty = 2)
text(x = observed_num_unique, y = 8 * 0.9,
     labels = paste("Observed #CHR haplotypes =", observed_num_unique), col = "red", pos = 4)
text(x = observed_num_SYM_unique, y = 8 * 0.9,
     labels = paste("Observed #SYM haplotypes =", observed_num_SYM_unique), col = "purple", pos = 4)