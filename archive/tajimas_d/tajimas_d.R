#
# Estimation and testing of Tajima's D for core genes
#

library(ape)
library(pegas)
library(dplyr)
library(ggplot2)

# Define the folder containing the FASTA files
folder_path <- "data/core_genes/chr"

# Get a list of all FASTA files in the folder
fasta_files <- list.files(path = folder_path, pattern = "\\.fna$", full.names = TRUE)

# Initialize a data frame to store the results
results <- data.frame(file = character(), tajimas_d = numeric(), stringsAsFactors = FALSE)

# Loop through each FASTA file
for (file in fasta_files) {
  # Load the FASTA file as a DNAbin object
  dna_sequences <- fasta2DNAbin(file)
  
  tajima_d_values <- tajima.test(dna_sequences)
  
  # Store the results in the data frame
  file_name <- basename(file)
  file_results <- data.frame(file = file_name, tajimas_d = tajima_d_values, stringsAsFactors = FALSE)
  results <- rbind(results, file_results)
}


write.csv(results, file='data/tajimasD_chr.csv', quote = F, row.names = F)


# Generate null distribution by resampling
set.seed(123)  # For reproducibility
num_resamples <- 100000  # Number of bootstrap samples

results <- read.csv(file='data/tajimasD_chr.csv')

hist(results$tajimas_d.D)


null_distribution <- replicate(num_resamples, {
  resampled_genes <- sample(results$tajimas_d.D, 2, replace = TRUE)
  mean(resampled_genes)
})

hist(null_distribution)

# Compare gene-specific Tajima's D values to the null distribution
threshold <- quantile(null_distribution, probs = c(0.025, 0.975))  # 95% confidence interval
threshold

# Identify genes with extreme Tajima's D values
extreme_genes <- results %>%
  filter(tajimas_d.D < threshold[1] | tajimas_d.D > threshold[2])

length(extreme_genes$tajimas_d.D)

extreme_genes


# Plot the null distribution
hist(null_distribution, breaks = 50, main = "Null Distribution of Tajima's D",
     xlab = "Tajima's D", col = "lightblue")

# Add vertical lines for the threshold
abline(v = threshold, col = "red", lty = 2)

# Plot the Tajima's D values for each gene
plot(results$tajimas_d.D, pch = 19, col = "blue",
     main = "Tajima's D Values per Gene", xlab = "Gene", ylab = "Tajima's D")

############################
# Tajima's D for sym genes #
############################
folder_path <- "data/core_genes/sym"


# Get a list of all FASTA files in the folder
fasta_files <- list.files(path = folder_path, pattern = "\\.fasta$", full.names = TRUE)

# Initialize a data frame to store the results
results <- data.frame(file = character(), tajimas_d = numeric(), stringsAsFactors = FALSE)

# Loop through each FASTA file
for (file in fasta_files) {
  # Load the FASTA file as a DNAbin object
  dna_sequences <- fasta2DNAbin(file)
  
  tajima_d_values <- tajima.test(dna_sequences)
  
  # Store the results in the data frame
  file_name <- basename(file)
  file_results <- data.frame(file = file_name, tajimas_d = tajima_d_values, stringsAsFactors = FALSE)
  results <- rbind(results, file_results)
}


write.csv(results, file='data/tajimasD_sym.csv', quote = F, row.names = F)


# Generate null distribution by resampling
set.seed(123)  # For reproducibility
num_resamples <- 100000  # Number of bootstrap samples

results <- read.csv(file='data/tajimasD_sym.csv')

hist(results$tajimas_d.D)


null_distribution <- replicate(num_resamples, {
  resampled_genes <- sample(results$tajimas_d.D, 2, replace = TRUE)
  mean(resampled_genes)
})

hist(null_distribution)

# Compare gene-specific Tajima's D values to the null distribution
threshold <- quantile(null_distribution, probs = c(0.025, 0.975))  # 95% confidence interval
threshold

# Identify genes with extreme Tajima's D values
extreme_genes <- results %>%
  filter(tajimas_d.D < threshold[1] | tajimas_d.D > threshold[2])

length(extreme_genes$tajimas_d.D)

extreme_genes


# Plot the null distribution
hist(null_distribution, breaks = 50, main = "Null Distribution of Tajima's D",
     xlab = "Tajima's D", col = "lightblue")

# Add vertical lines for the threshold
abline(v = threshold, col = "red", lty = 2)

# Plot the Tajima's D values for each gene
plot(results$tajimas_d.D, pch = 19, col = "blue",
     main = "Tajima's D Values per Gene", xlab = "Gene", ylab = "Tajima's D")

