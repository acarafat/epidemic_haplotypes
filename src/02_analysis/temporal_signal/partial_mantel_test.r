# Load required libraries
library(ape)
library(vegan)
library(geosphere)

#######################
# Partial Mantel Test #
#######################

# 1. Load Data
meta <- read.csv("data/meta/meta_all.csv")
dna <- read.dna("data/gubbins/gubbins_beast_epidemic.fasta", format = "fasta")

# 2. Extract Base Strain Names from FASTA
# Removes the "__Year" suffix to match the 'Strain' column in meta
headers <- labels(dna)
clean_headers <- sub("__.*", "", headers)

# 3. Identify Complete and Overlapping Samples
# Filter out any metadata rows that are missing coordinates (just in case)
meta_complete <- meta[!is.na(meta$Latitude) & !is.na(meta$Longitude), ]

# Find the common denominator: Strains present in BOTH the FASTA and the complete metadata
common_strains <- intersect(clean_headers, meta_complete$Strain)
cat("Number of samples with complete Genetic, Temporal, and Spatial data:", length(common_strains), "\n")

# 4. Prune and Align Data
# Subset the DNA object to only include the common strains
dna_pruned <- dna[clean_headers %in% common_strains, ]

# Extract the final headers from the pruned DNA object to ensure exact ordering
final_headers <- labels(dna_pruned)
final_clean_headers <- sub("__.*", "", final_headers)

# Subset and order the metadata to exactly match the pruned DNA object
meta_pruned <- meta_complete[match(final_clean_headers, meta_complete$Strain), ]

# 5. Calculate Distance Matrices
# All matrices will now have identical dimensions and row/column orders

# A. Genetic Distance Matrix
gen_dist <- dist.dna(dna_pruned, model = "raw", pairwise.deletion = TRUE)

# B. Temporal Distance Matrix
years_vector <- as.numeric(sub(".*__", "", final_headers))
temp_dist <- dist(years_vector)

# C. Spatial Distance Matrix (in Kilometers)
coords_pruned <- meta_pruned[, c("Longitude", "Latitude")]
geo_matrix_meters <- distm(coords_pruned, fun = distHaversine)
geo_matrix_km <- geo_matrix_meters / 1000

# Optional: Add rownames/colnames for manual inspection
rownames(geo_matrix_km) <- final_headers
colnames(geo_matrix_km) <- final_headers
geo_dist <- as.dist(geo_matrix_km)

# 6. Final Sanity Check
if(any(is.na(gen_dist)) | any(is.na(temp_dist)) | any(is.na(geo_dist))) {
  stop("Error: NAs detected in matrices. Check for sequences with zero overlap.")
}

if(length(labels(gen_dist)) != length(labels(geo_dist))) {
  stop("Error: Matrix dimensions do not match.")
}

# 7. Run the Partial Mantel Test
# Testing Genetic distance against Temporal distance, controlling for Spatial distance
set.seed(123) # Optional: Ensures reproducibility of permutations
mantel_result <- mantel.partial(gen_dist, temp_dist, geo_dist, 
                                method = "pearson", permutations = 999)

print(mantel_result)
