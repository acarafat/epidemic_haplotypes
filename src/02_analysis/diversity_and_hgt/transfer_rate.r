# Compare transfer rate

sym <- read.csv("data/generax/event_ratio_report.csv", header=T)
chr <- read.csv("data/generax/chr/event_ratio_report.csv", header=T)

hist(sym$T.Leaf.ratio)
hist(chr$T.Leaf.ratio)

set.seed(42) # for reproducibility

sample_small <- sym$T.Leaf.ratio
sample_large <- chr$T.Leaf.ratio


data_df <- data.frame(
  value = c(sample_small, sample_large),
  group = factor(c(rep("Small_11", 11), rep("Large_107", 107)))
)


mean_small <- mean(sample_small)
mean_large <- mean(sample_large)
observed_diff <- mean_small - mean_large


cat("--- Observed Data ---\n")
cat(paste("Mean (n=10):", round(mean_small, 3), "\n"))
cat(paste("Mean (n=107):", round(mean_large, 3), "\n"))
cat(paste("Observed Difference (Small - Large):", round(observed_diff, 3), "\n\n"))


num_simulations <- 10000
diff_distribution <- numeric(num_simulations)
n1 <- length(sample_small) # size of the first group (11)
n2 <- length(sample_large) # size of the second group (107)
total_n <- n1 + n2


cat(paste("Running Permutation Test with", num_simulations, "simulations...\n"))

for (i in 1:num_simulations) {
  # Shuffle the combined values
  shuffled_values <- sample(data_df$value)
  
  # Randomly reassign the shuffled values to the two original group sizes
  permuted_group1 <- shuffled_values[1:n1]
  permuted_group2 <- shuffled_values[(n1 + 1):total_n]
  
  # Calculate the difference in means for this random permutation
  permuted_diff <- mean(permuted_group1) - mean(permuted_group2)
  
  # Store the result
  diff_distribution[i] <- permuted_diff
}

p_value <- sum(abs(diff_distribution) >= abs(observed_diff)) / num_simulations

cat("\n--- Permutation Test Results ---\n")
cat(paste("P-value:", round(p_value, 4), "\n"))

if (p_value < 0.05) {
  cat("Conclusion: The difference in means is statistically significant (p < 0.05).\n")
} else {
  cat("Conclusion: The difference in means is NOT statistically significant (p >= 0.05).\n")
}

hist(diff_distribution, 
     main = "Permutation Distribution of Mean Differences",
     xlab = "Difference in Means (Random Permutations)",
     ylab = "Frequency",
     col = "lightblue", border = "white",
     xlim = c(-0.07, 0.35))

# Add a vertical line for the observed difference
abline(v = observed_diff, col = "red", lwd = 2, lty = 2)
text(x = observed_diff, y = max(hist(diff_distribution, plot = FALSE)$counts) * 0.9, 
     labels = "Observed Diff", pos = 4, col = "red")

