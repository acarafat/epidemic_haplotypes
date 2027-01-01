# Distance calculation
library(sf)

meta <- smoofmeta <- read.table('data/meta/meta_ncbi_ani.csv', sep=',', header = T)

#sub_meta <- meta[meta$SYM_haplotype == "D16_A14_L1_Z6", c('Site', 'Latitude', 'Longitude')]
sub_meta <- meta[meta$CHR_haplotype == "K21_R23_I55_G4", c('Site', 'Latitude', 'Longitude')]
sub_meta <- sub_meta[!is.na(sub_meta$Latitude) & !is.na(sub_meta$Longitude), ]

sf_data <- st_as_sf(sub_meta, coords = c("Longitude", "Latitude"), crs = 4326)

dist_matrix <- st_distance(sf_data)
max_dist <- max(dist_matrix)

# Print the result
print(max_dist)

# Abundance in metapopulation
real_meta <- meta[!is.na(meta$Longitude), ]
dim(real_meta)

(dim(real_meta[which(real_meta$CHR_haplotype == "K21_R23_I55_G4"), ])[1] / 507) * 100

# Local frequency
table(real_meta[which(real_meta$SYM_haplotype == "D8_A28_L17_Z3"), ]$Site)
table(real_meta$Site)

(7/112) * 100
