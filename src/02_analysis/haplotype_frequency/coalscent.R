# Simulation
# Are the dominant haplotypes significantly different from null distribution using a neutral evolution?
library(coala)
library(dplyr)
library(ggplot2)
library(pegas)
library(ape)
library(PopGenome)


chr_aln <- read.dna(file ="data/core_genes/chr_concatenated.fna", format='fasta')
sym_aln <- read.dna(file ="data/core_genes/core_SYM_aln.unique.fasta", format='fasta')

chr_4gene_aln <- read.dna(file = 'data/beast/4_gene_CHR/chr.meta.concatenated.fasta', format='fasta')
sym_4gene_aln <- read.dna(file = 'data/tree/seqs/sym.meta.concatenated.fasta', format='fasta')


#--------------
# compute theta
#--------------- 

pairwise_diffs <- dist.dna(sym_aln, model = "raw", as.matrix = TRUE)
theta_pi <- mean(pairwise_diffs[upper.tri(pairwise_diffs)])
print(paste("Tajima's theta (θ_π) =", theta_pi))

#
pegas::theta.s(chr_aln)
pegas::theta.s(chr_4gene_aln)
pegas::theta.s(sym_4gene_aln)

n <- nrow(chr_aln)

# Number of segregating sites
S <- length(seg.sites(chr_aln))  # seg.sites() returns positions of variable sites

# Watterson's theta
a_n <- sum(1 / (1:(n-1)))
theta_W <- S / a_n
theta_W

# Tajima pi
chr_4gene_aln

#----------------------------------------------------------------------------
# Tajima's D overall on the core gene alignment
#----------------------------------------------------------------------------

# Compute Tajima's D# Cosym_alnmpute Tajima's D
tajima_result <- tajima.test(chr_aln)
print(tajima_result) # If significantly negative, it suggests a recent population expansion or positive selection.

tajima_result <- tajima.test(sym_aln)
print(tajima_result) # If significantly negative, it suggests a recent population expansion or positive selection.


tajima.test(chr_4gene_aln)
tajima.test(sym_4gene_aln)

# Compute Fu Li  D and F

chr_haplo <- haplotype(chr_aln)
sym_haplo <- haplotype(sym_aln)

chr_haplo_freqs <- summary(chr_haplo)
sym_haplo_freqs <- summary(sym_haplo)

get.neutrality(chr_haplo_freqs)


###################################
# Simulating coalscent haplotypes #
###################################

# Load the metadata
meta <- read.table('data/meta/meta_clade.csv', sep=',', header = T)

# Calculate observed frequencies for CHR
observed_haplotype_data <- as.data.frame(table(meta$CHR_haplotype))
colnames(observed_haplotype_data) <- c("haplotype", "count")

observed_haplotype_data <- observed_haplotype_data %>%
  mutate(frequency = count / sum(count)) %>%
  arrange(desc(frequency))

total_samples <- sum(observed_haplotype_data$count)
num_unique_haplotypes_observed <- nrow(observed_haplotype_data)

# Calculate observed frequencies for SYM
#observed_SYM_haplotype_data <- as.data.frame(table(meta$SYM_haplotype))
#colnames(observed_SYM_haplotype_data) <- c("haplotype", "count")

#observed_SYM_haplotype_data <- observed_SYM_haplotype_data %>%
#  mutate(frequency = count / sum(count)) %>%
#  arrange(desc(frequency))

#total_SYM_samples <- sum(observed_SYM_haplotype_data$count)
#num_unique_SYM_haplotypes_observed <- nrow(observed_SYM_haplotype_data)


# CHR
# Effective pop size: 10000
# Mutation rate: 2.23e-5 per site per year

# Testing neutral model
#Ne <- 10650200.42089 # Effective population size: 10B
mutation_rate_per_site <- 9.1235e-9 # Per site per generation 

Ne <- 100000 # Effective population size: 10B
#mutation_rate_per_site <- 2.8644e-8 # Per site per generation

sequence_length <- 68865 # Length of the haplotype region 
recombination_rate_per_site <- 0 # Per site per generation: assuming no recombination
num_samples_per_sim <- total_samples # Match your observed total samples
num_simulations <- 200 # Number of neutral simulations to run

# Calculate theta and rho for ms/coala
# theta = 4 * Ne * mu * L (for diploid, 2*Ne*mu*L for haploid)
# rho = 4 * Ne * r * L (for diploid, 2*Ne*r*L for haploid)
# Assuming haploid bacteria:
theta <- 2 * Ne * mutation_rate_per_site * sequence_length

rho <- 2 * Ne * recombination_rate_per_site * sequence_length

message(paste("Simulating with theta =", theta, "and rho =", rho))

# --- Simulate Neutral Evolution using coala ---

# Define the coalescent model
# We'll use a finite sites model for more realistic haplotype generation.
# For simplicity, we'll assume a single population.
# Although I have 15 sampling sites, but can simulate that later with coala
# but it adds complexity. For a first pass, treating it as a single well-mixed
# population of 'total_samples' individuals is a reasonable starting point.
model <- coala::coal_model(
  sample_size = 507, # sample size for 4 gene based CHR haplotypes
  loci_length = 2095, # lenght of 4 gene based haplotye
  ploidy = 1,
  loci_number = 1 # Four locus per haplotype
) +
  #coala::feat_mutation(rate = theta, model = "HKY", tstv_ratio = 5.972, base_frequencies = c(0.117, 0.393, 0.37, 0.12) ) + # Mutation rate per site per generation
  coala::feat_mutation(rate = 158.1251, model = "IFS" ) + # Mutation rate per site per generation
  coala::feat_recombination(rate = rho) + # Recombination rate per site per generation
  coala::sumstat_seg_sites(name = "seg_sites")


# Store simulated haplotype frequencies
simulated_most_frequent_hap_freqs <- numeric(num_simulations)
simulated_num_unique_haplotypes <- numeric(num_simulations)


# Loop for simulations
for (i in 1:num_simulations) {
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
    
    if (length(sim_haplotypes) > 0) {
      sim_haplotype_counts <- table(sim_haplotypes)
      sim_haplotype_freqs <- sim_haplotype_counts / sum(sim_haplotype_counts)
      
      if (length(sim_haplotype_freqs) > 0) {
        simulated_most_frequent_hap_freqs[i] <- max(sim_haplotype_freqs)
        simulated_num_unique_haplotypes[i] <- length(sim_haplotype_freqs)
      } else {
        # This case means all samples might be identical after processing (e.g., only one haplotype found)
        simulated_most_frequent_hap_freqs[i] <- 1 # If no diversity, one haplotype has 100% frequency
        simulated_num_unique_haplotypes[i] <- 1 # Only one unique haplotype
      }
    } else {
      # This branch implies sim_haplotypes was empty after apply, which is highly unlikely with samples > 0
      simulated_most_frequent_hap_freqs[i] <- 0
      simulated_num_unique_haplotypes[i] <- 0
    }
  } else {
    # This block handles scenarios where NO segregating sites are generated.
    # This can happen if theta (mutation rate) is very low, or if the sample size is very small.
    # In such a case, all sampled individuals are identical, meaning only one haplotype exists.
    simulated_most_frequent_hap_freqs[i] <- 1 # If no diversity, one haplotype has 100% frequency
    simulated_num_unique_haplotypes[i] <- 1 # Only one unique haplotype
  }
}

# Compare observed haplotype frequencies to simulated distribution
obs_k <- as.vector(table(meta$CHR_haplotype)) / sum(table(meta$CHR_haplotype))
sim_k <- as.vector(sim_haplotype_freqs)
ks_result <- ks.test(obs_k, sim_k)
print(ks_result)


# --- Statistical Testing (Permutation Test / Monte Carlo P-value) ---


# Test for the most frequent haplotype
head(observed_haplotype_data)
observed_max_freq <- observed_haplotype_data$frequency[1] 
observed_max_freq2 <- observed_haplotype_data$frequency[2] 
observed_max_freq3 <- observed_haplotype_data$frequency[3] # Frequency of your most frequent haplotype
#observed_max_SYM_freq <- observed_SYM_haplotype_data$frequency[1] # Frequency of your most frequent haplotype

(p_value_max_freq <- sum(simulated_most_frequent_hap_freqs >= observed_max_freq) / num_simulations)
(p_value_max_freq <- sum(simulated_most_frequent_hap_freqs >= 0.10) / num_simulations)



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
     xlim = c(0, 0.2)
)
abline(v = observed_max_freq, col = "red", lwd = 2, lty = 2)
abline(v = observed_max_freq2, col = "blue", lwd = 2, lty = 2)
abline(v = observed_max_freq3, col = "blue", lwd = 2, lty = 2)

text(x = observed_max_freq, y = 15,
     labels = observed_haplotype_data$haplotype[1], col = "red", pos = 4,cex = 0.5) 
text(x = observed_max_freq2, y = 15,
     labels = observed_haplotype_data$haplotype[2], col = "blue", pos = 4,cex = 0.5) 
text(x = observed_max_freq3, y = 14,
     labels = observed_haplotype_data$haplotype[3], col = "blue", pos = 4,cex = 0.5) 




#text(x = observed_max_SYM_freq, y = 25 * 0.9,
#     labels = paste("D53_A9_L7_Z3 =", round(observed_max_SYM_freq, 3)), col = "green", pos = 4)
#dev.off()

# Distribution of number of unique haplotypes under neutrality
#png("dist_unique_haplotype.png")
hist(simulated_num_unique_haplotypes,
     main = "Distribution of Number of Unique Haplotypes (Neutral Model)",
     xlab = "Number of Unique Haplotypes",
     xlim = c(200, 300),
     breaks = 30, col = "lightgreen", border = "black"
)
abline(v = observed_num_unique, col = "red", lwd = 2, lty = 2)
abline(v = observed_num_SYM_unique, col = "purple", lwd = 2, lty = 2)
text(x = observed_num_unique, y = 8 * 0.9,
     labels = paste("Observed #CHR haplotypes =", observed_num_unique), col = "red", pos = 4)
text(x = observed_num_SYM_unique, y = 8 * 0.9,
     labels = paste("Observed #SYM haplotypes =", observed_num_SYM_unique), col = "purple", pos = 4)
#dev.off()




######################################################################
# Observe haplotype frequency in neutral model for a single population
######################################################################

# Load the metadata
meta <- read.table('data/meta/meta_clade.csv', sep=',', header = T)

table(meta$Site)
# ANZ BCR BMR CLA GOR  GP GUA  HR MLR MOT PIS SCI SDM  SR UCR WHT YUC 
#  10  37 112  73  13  11   1  24  12  24   3  53  78  19  19   2  16
# Inspect these communities seperately

# Calculate observed frequencies for CHR
BMR_haplotype_data <- as.data.frame(table(meta[which(meta$Site == 'SCI'),]$CHR_haplotype))
colnames(BMR_haplotype_data) <- c("haplotype", "count")

BMR_haplotype_data <- BMR_haplotype_data %>%
  mutate(frequency = count / sum(count)) %>%
  arrange(desc(frequency))

total_samples <- sum(BMR_haplotype_data$count)
total_samples
num_unique_haplotypes_observed <- nrow(BMR_haplotype_data)


model <- coala::coal_model(
  sample_size = dim(BMR_haplotype_data)[1], # sample size for 4 gene based CHR haplotypes in BMR
  loci_length = 2095, # lenght of 4 gene based haplotye
  ploidy = 1,
  loci_number = 1 # Four locus per haplotype
) +
  #coala::feat_mutation(rate = theta, model = "HKY", tstv_ratio = 5.972, base_frequencies = c(0.117, 0.393, 0.37, 0.12) ) + # Mutation rate per site per generation
  coala::feat_mutation(rate = 158.1251, model = "IFS" ) + # Mutation rate per site per generation
  coala::feat_recombination(rate = rho) + # Recombination rate per site per generation
  coala::sumstat_seg_sites(name = "seg_sites")


# Store simulated haplotype frequencies
num_simulations <- 200

simulated_most_frequent_hap_freqs <- numeric(num_simulations)
simulated_num_unique_haplotypes <- numeric(num_simulations)


# Loop for simulations
for (i in 1:num_simulations) {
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
    
    if (length(sim_haplotypes) > 0) {
      sim_haplotype_counts <- table(sim_haplotypes)
      sim_haplotype_freqs <- sim_haplotype_counts / sum(sim_haplotype_counts)
      
      if (length(sim_haplotype_freqs) > 0) {
        simulated_most_frequent_hap_freqs[i] <- max(sim_haplotype_freqs)
        simulated_num_unique_haplotypes[i] <- length(sim_haplotype_freqs)
      } else {
        # This case means all samples might be identical after processing (e.g., only one haplotype found)
        simulated_most_frequent_hap_freqs[i] <- 1 # If no diversity, one haplotype has 100% frequency
        simulated_num_unique_haplotypes[i] <- 1 # Only one unique haplotype
      }
    } else {
      # This branch implies sim_haplotypes was empty after apply, which is highly unlikely with samples > 0
      simulated_most_frequent_hap_freqs[i] <- 0
      simulated_num_unique_haplotypes[i] <- 0
    }
  } else {
    # This block handles scenarios where NO segregating sites are generated.
    # This can happen if theta (mutation rate) is very low, or if the sample size is very small.
    # In such a case, all sampled individuals are identical, meaning only one haplotype exists.
    simulated_most_frequent_hap_freqs[i] <- 1 # If no diversity, one haplotype has 100% frequency
    simulated_num_unique_haplotypes[i] <- 1 # Only one unique haplotype
  }
}

# --- Statistical Testing (Permutation Test / Monte Carlo P-value) ---

# Test for the most frequent haplotype
head(BMR_haplotype_data)
observed_max_freq <- BMR_haplotype_data$frequency[1] # Frequency of your most frequent haplotype
#observed_max_freq <- BMR_haplotype_data$frequency[2] # Frequency of your most frequent haplotype
(p_value_max_freq <- sum(simulated_most_frequent_hap_freqs >= observed_max_freq) / num_simulations)
(p_value_max_freq <- sum(simulated_most_frequent_hap_freqs >= 0.10) / num_simulations)
observed_max_freq

# Or for the overall number of unique haplotypes
(observed_num_unique <- nrow(BMR_haplotype_data))
(p_value_num_unique <- sum(simulated_num_unique_haplotypes <= observed_num_unique) / num_simulations)
cat("Observed number of unique haplotypes:", observed_num_unique, "\n")
cat("P-value for observed number of unique haplotypes being significantly low:", p_value_num_unique, "\n")


# ---  Visualization ---
# Distribution of most frequent haplotype frequencies under neutrality

#png("dist_frequent_haplotype.png")
hist(simulated_most_frequent_hap_freqs,
     main = "Distribution of Most Frequent Haplotype Frequencies (Neutral Model)",
     xlab = "Most Frequent Haplotype Frequency",
     breaks = 30, col = "lightblue", border = "black",
     xlim = c(0, 0.2)
)
abline(v = observed_max_freq, col = "red", lwd = 2, lty = 2)
#abline(v = observed_max_SYM_freq, col = "green", lwd = 2, lty = 2)
text(x = observed_max_freq, y = 25 * 0.9,
     labels = paste("K1_R1_I1_G1 =", round(observed_max_freq, 3)), col = "red", pos = 4) 





##########################################################
# Simulating coalscent haplotypes for SYM metapopulation #
##########################################################

# Load the metadata
meta <- read.table('data/meta/meta_clade.csv', sep=',', header = T)

# Compute theta
sym_4gene_aln <- read.dna(file = 'data/tree/seqs/sym.meta.concatenated.fasta', format='fasta')
pegas::theta.s(sym_4gene_aln)


# Calculate observed frequencies for CHR
observed_haplotype_data <- as.data.frame(table(meta$SYM_haplotype))
colnames(observed_haplotype_data) <- c("haplotype", "count")

observed_haplotype_data <- observed_haplotype_data %>%
  mutate(frequency = count / sum(count)) %>%
  arrange(desc(frequency))

total_samples <- sum(observed_haplotype_data$count)
num_unique_haplotypes_observed <- nrow(observed_haplotype_data)

# --- Simulate Neutral Evolution using coala ---

# Define the coalescent model
# We'll use a finite sites model for more realistic haplotype generation.
# For simplicity, we'll assume a single population.
# Although I have 15 sampling sites, but can simulate that later with coala
# but it adds complexity. For a first pass, treating it as a single well-mixed
# population of 'total_samples' individuals is a reasonable starting point.
model <- coala::coal_model(
  sample_size = 507, # sample size for 4 gene based CHR haplotypes
  loci_length = 2606, # lenght of 4 gene based haplotye
  ploidy = 1,
  loci_number = 1 # Four locus per haplotype
) +
  #coala::feat_mutation(rate = theta, model = "HKY", tstv_ratio = 5.972, base_frequencies = c(0.117, 0.393, 0.37, 0.12) ) + # Mutation rate per site per generation
  coala::feat_mutation(rate =  121.386, model = "IFS" ) + # Mutation rate per site per generation
  coala::feat_recombination(rate = rho) + # Recombination rate per site per generation
  coala::sumstat_seg_sites(name = "seg_sites")


# Store simulated haplotype frequencies
simulated_most_frequent_hap_freqs <- numeric(num_simulations)
simulated_num_unique_haplotypes <- numeric(num_simulations)


# Loop for simulations
for (i in 1:num_simulations) {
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
    
    if (length(sim_haplotypes) > 0) {
      sim_haplotype_counts <- table(sim_haplotypes)
      sim_haplotype_freqs <- sim_haplotype_counts / sum(sim_haplotype_counts)
      
      if (length(sim_haplotype_freqs) > 0) {
        simulated_most_frequent_hap_freqs[i] <- max(sim_haplotype_freqs)
        simulated_num_unique_haplotypes[i] <- length(sim_haplotype_freqs)
      } else {
        # This case means all samples might be identical after processing (e.g., only one haplotype found)
        simulated_most_frequent_hap_freqs[i] <- 1 # If no diversity, one haplotype has 100% frequency
        simulated_num_unique_haplotypes[i] <- 1 # Only one unique haplotype
      }
    } else {
      # This branch implies sim_haplotypes was empty after apply, which is highly unlikely with samples > 0
      simulated_most_frequent_hap_freqs[i] <- 0
      simulated_num_unique_haplotypes[i] <- 0
    }
  } else {
    # This block handles scenarios where NO segregating sites are generated.
    # This can happen if theta (mutation rate) is very low, or if the sample size is very small.
    # In such a case, all sampled individuals are identical, meaning only one haplotype exists.
    simulated_most_frequent_hap_freqs[i] <- 1 # If no diversity, one haplotype has 100% frequency
    simulated_num_unique_haplotypes[i] <- 1 # Only one unique haplotype
  }
}

# Compare observed haplotype frequencies to simulated distribution
obs_k <- as.vector(table(meta$SYM_haplotype)) / sum(table(meta$SYM_haplotype))
sim_k <- as.vector(sim_haplotype_freqs)
ks_result <- ks.test(obs_k, sim_k)
print(ks_result)


# --- Statistical Testing (Permutation Test / Monte Carlo P-value) ---
# Test for the most frequent haplotype
head(observed_haplotype_data)
observed_max_freq <- observed_haplotype_data$frequency[1] # Frequency of your most frequent haplotype

(p_value_max_freq <- sum(simulated_most_frequent_hap_freqs >= observed_max_freq) / num_simulations)



cat("\nObserved most frequent haplotype frequency:", observed_max_freq, "\n")
cat("P-value for observed most frequent haplotype being significantly high:", p_value_max_freq, "\n")


# Or for the overall number of unique haplotypes
observed_num_unique <- nrow(observed_haplotype_data)

p_value_num_unique <- sum(simulated_num_unique_haplotypes <= observed_num_unique) / num_simulations

cat("Observed number of unique haplotypes:", observed_num_unique, "\n")
cat("P-value for observed number of unique haplotypes being significantly low:", p_value_num_unique, "\n")


# ---  Visualization ---
# Distribution of most frequent haplotype frequencies under neutrality

#png("dist_frequent_haplotype.png")
hist(simulated_most_frequent_hap_freqs,
     main = "Distribution of Most Frequent Haplotype Frequencies (Neutral Model)",
     xlab = "Most Frequent Haplotype Frequency",
     breaks = 30, col = "lightblue", border = "black",
     xlim = c(0, 0.2)
)
abline(v = observed_max_freq, col = "red", lwd = 2, lty = 2)
#abline(v = observed_max_SYM_freq, col = "green", lwd = 2, lty = 2)
text(x = observed_max_freq, y = 25 * 0.9,
     labels = paste("K1_R1_I1_G1 =", round(observed_max_freq, 3)), col = "red", pos = 4) 
#text(x = observed_max_SYM_freq, y = 25 * 0.9,
#     labels = paste("D53_A9_L7_Z3 =", round(observed_max_SYM_freq, 3)), col = "green", pos = 4)
#dev.off()

# Distribution of number of unique haplotypes under neutrality
#png("dist_unique_haplotype.png")
hist(simulated_num_unique_haplotypes,
     main = "Distribution of Number of Unique Haplotypes (Neutral Model)",
     xlab = "Number of Unique Haplotypes",
     xlim = c(200, 300),
     breaks = 30, col = "lightgreen", border = "black"
)
abline(v = observed_num_unique, col = "red", lwd = 2, lty = 2)
abline(v = observed_num_SYM_unique, col = "purple", lwd = 2, lty = 2)
text(x = observed_num_unique, y = 8 * 0.9,
     labels = paste("Observed #CHR haplotypes =", observed_num_unique), col = "red", pos = 4)
text(x = observed_num_SYM_unique, y = 8 * 0.9,
     labels = paste("Observed #SYM haplotypes =", observed_num_SYM_unique), col = "purple", pos = 4)
#dev.off()
