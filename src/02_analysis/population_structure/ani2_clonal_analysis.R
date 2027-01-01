###############################################################################
## ANI2 (B. canariense) clonal structure analysis
##
## Input : Gubbins filtered_polymorphic_sites.fasta  (recombination-masked)
##         rhierBAPS partition (hb.results)
##         strain metadata (Strain, CHR_haplotype, Host, Site)
##
## Output: MSN (donut: lineage fill + MLSA haplotype ring + clonal-group label)
##         pairwise distance histograms (within vs between lineage)
##         threshold sweep + ARI stability curve
##         clonal group tables
##
## NOTE on distances: Gubbins masks recombinant tracts per-taxon as 'n'.
##   We restrict to sites callable in ALL isolates so every pairwise distance
##   rests on the identical site set (no extrapolation, no pair-specific bias).
###############################################################################

library(ape)
library(adegenet)
library(poppr)
library(igraph)
library(dplyr)
library(aricode)

dir.create("Results", showWarnings = FALSE)

## ---------------------------------------------------------------------------
## 0. Settings
## ---------------------------------------------------------------------------
FASTA   <- "data/gubbins/gubbins_out.filtered_polymorphic_sites.fasta"
META    <- "data/meta/meta_clade.csv"
DROP    <- c("13LoS28_1", "CW1", "Reference")
TARGET  <- 2                                  # rhierBAPS level-1 cluster
SEED    <- 69

# level-2 id -> subcluster label
SUBMAP  <- c("5" = "cluster2.1", "4" = "cluster2.2",
             "6" = "cluster2.3", "7" = "cluster2.4")

EPI_HAPS <- c("K1_R1_I1_G1", "K1_R1_I3_G1", "K1_R3_I1_G1")

clustercolors <- c("cluster2.1" = "#d1495b", "cluster2.2" = "#00798c",
                   "cluster2.3" = "darkgreen", "cluster2.4" = "darkorange")
epicolors     <- c("K1_R1_I1_G1" = "#d1495b", "K1_R1_I3_G1" = "#00798c",
                   "K1_R3_I1_G1" = "#edae49", "Other" = "grey60")

MISS <- c("n", "N", "-", "?")

## ---------------------------------------------------------------------------
## 1. Load alignment + metadata, subset to target cluster
## ---------------------------------------------------------------------------
dna  <- read.dna(FASTA, format = "fasta")
meta <- read.table(META, header = TRUE, sep = ",", quote = "")

partition <- hb.results$partition.df
target    <- partition %>% filter(`level 1` == TARGET)
cat("rhierBAPS level-2 composition of cluster", TARGET, ":\n")
print(table(target$`level 2`))

target_isolates <- setdiff(target$Isolate, DROP)
missing_in_aln  <- setdiff(target_isolates, labels(dna))
if (length(missing_in_aln)) {
  warning("isolates not in alignment: ", paste(missing_in_aln, collapse = ", "))
  target_isolates <- intersect(target_isolates, labels(dna))
}

dna_sub <- as.matrix(dna)[target_isolates, ]
cat(sprintf("\n%d isolates x %d variable sites\n",
            nrow(dna_sub), ncol(dna_sub)))

## ---------------------------------------------------------------------------
## 2. Metadata: subcluster + epidemic haplotype, aligned to alignment order
## ---------------------------------------------------------------------------
ids <- rownames(dna_sub)

sub_lookup <- setNames(SUBMAP[as.character(target$`level 2`)], target$Isolate)

md <- meta[match(ids, meta$Strain), c("Strain", "CHR_haplotype", "Host", "Site")]
stopifnot(!anyNA(md$Strain))                       # every isolate has metadata

md$subcluster <- unname(sub_lookup[ids])
md$epidemic   <- ifelse(md$CHR_haplotype %in% EPI_HAPS, md$CHR_haplotype, "Other")

if (anyNA(md$subcluster)) {
  warning("no subcluster for: ", paste(ids[is.na(md$subcluster)], collapse = ", "))
}
cat("\nsubcluster sizes:\n"); print(table(md$subcluster, useNA = "ifany"))
cat("\nepidemic haplotypes:\n"); print(table(md$epidemic))

sc <- setNames(md$subcluster, md$Strain)           # strain -> lineage

## ---------------------------------------------------------------------------
## 3. Masking load + common-site distance matrix
## ---------------------------------------------------------------------------
# Character matrix (apply() on DNAbin gives raw bytes -- convert first)
chr <- as.character(dna_sub)
dim(chr) <- dim(dna_sub); dimnames(chr) <- dimnames(dna_sub)

bad <- matrix(chr %in% MISS, nrow = nrow(chr), dimnames = dimnames(chr))

n_frac <- rowMeans(bad)
cat(sprintf("\nmasked fraction: %.1f%% overall\n", 100 * mean(bad)))
cat("\nmasking per lineage (recombination load):\n")
print(tapply(n_frac, sc[names(n_frac)], summary))

pdf("Results/01_masking_by_lineage.pdf", width = 7, height = 5)
boxplot(n_frac ~ sc[names(n_frac)], ylab = "Fraction masked", xlab = "",
        main = "Gubbins masking load by lineage")
dev.off()

keep <- colSums(bad) == 0
cat(sprintf("\n%d / %d sites callable in all isolates (%.1f%%)\n",
            sum(keep), ncol(dna_sub), 100 * mean(keep)))
stopifnot(sum(keep) > 1000)

dna_common <- dna_sub[, keep]
d <- dist.dna(dna_common, model = "N", as.matrix = TRUE)
d <- d[ids, ids]

lt <- lower.tri(d)
cat("\npairwise distances (common sites):\n"); print(summary(d[lt]))
cat(sprintf("pairs at 0 SNPs: %d | <=10: %d | <=50: %d\n",
            sum(d[lt] == 0), sum(d[lt] <= 10), sum(d[lt] <= 50)))

## ---------------------------------------------------------------------------
## 4. Distance distributions: within vs between lineage
## ---------------------------------------------------------------------------
pi_idx <- which(lt, arr.ind = TRUE)
pairs  <- data.frame(
  a    = ids[pi_idx[, 1]],
  b    = ids[pi_idx[, 2]],
  dist = d[lt],
  stringsAsFactors = FALSE
)
pairs$type <- ifelse(sc[pairs$a] == sc[pairs$b], "within", "between")
pairs$grp  <- ifelse(pairs$type == "within", sc[pairs$a], NA)

pdf("Results/02_distance_distributions.pdf", width = 11, height = 5)
par(mfrow = c(1, 2))
hist(pairs$dist, breaks = 80, main = "All pairs",
     xlab = "SNP distance (common sites)")
close_max <- quantile(pairs$dist, 0.05)
hist(pairs$dist[pairs$dist <= close_max], breaks = 50,
     main = sprintf("Closest 5%% (<= %.0f SNPs)", close_max),
     xlab = "SNP distance")
par(mfrow = c(1, 1))

# within vs between, overlaid
br <- seq(0, max(pairs$dist) + 5, length.out = 80)
hw <- hist(pairs$dist[pairs$type == "within"],  breaks = br, plot = FALSE)
hb <- hist(pairs$dist[pairs$type == "between"], breaks = br, plot = FALSE)
plot(hb, col = "#F8766D80", border = NA, main = "Within vs between lineage",
     xlab = "SNP distance", ylim = c(0, max(hw$counts, hb$counts)))
plot(hw, col = "#00BFC480", border = NA, add = TRUE)
legend("topright", c("between", "within"), fill = c("#F8766D80", "#00BFC480"),
       bty = "n")

# per lineage
par(mfrow = c(2, 2))
for (g in names(clustercolors)) {
  v <- pairs$dist[which(pairs$grp == g)]
  if (length(v) < 2) { plot.new(); title(paste(g, "(n<2)")); next }
  hist(v, breaks = 40, main = g, xlab = "SNP distance", col = clustercolors[g])
}
par(mfrow = c(1, 1))
dev.off()

## ---------------------------------------------------------------------------
## 5. Threshold sweep: how many multi-isolate groups, and are they stable?
## ---------------------------------------------------------------------------
hc <- hclust(as.dist(d), method = "single")

# Sweep range scaled to the data; adjust by eye after the first run
THR_MAX <- 150
thr     <- 0:THR_MAX

n_cl    <- sapply(thr, function(t) length(unique(cutree(hc, h = t))))
n_multi <- sapply(thr, function(t) sum(table(cutree(hc, h = t)) > 1))

# Stability of MEMBERSHIP (not just count) -- reference at the modal plateau
ref_thr <- thr[which.max(rle(n_multi)$lengths ==
                           max(rle(n_multi)$lengths))]
ref_thr <- thr[which(n_multi == as.integer(names(sort(table(n_multi),
                                                      decreasing = TRUE))[1]))]
ref_thr <- as.integer(median(ref_thr))
ref_thr <- 30
ref     <- cutree(hc, h = ref_thr)
ari     <- sapply(thr, function(t) ARI(ref, cutree(hc, h = t)))

stable <- thr[ari >= 0.9]
cat(sprintf("\nreference threshold: %d SNPs\n", ref_thr))
cat(sprintf("ARI >= 0.9 across %d - %d SNPs\n", min(stable), max(stable)))

pdf("Results/03_threshold_stability.pdf", width = 11, height = 5)
par(mfrow = c(1, 2))
plot(thr, n_multi, type = "s", lwd = 2, xlab = "Threshold (SNPs)",
     ylab = "Multi-isolate groups", main = "Group count")
abline(v = ref_thr, lty = 2, col = "red")

plot(thr, ari, type = "l", lwd = 2, ylim = c(0, 1),
     xlab = "Threshold (SNPs)",
     ylab = sprintf("ARI vs. partition at %d SNPs", ref_thr),
     main = "Membership stability")
rect(min(stable), 0, max(stable), 1, col = "#00000012", border = NA)
abline(h = 0.9, lty = 3); abline(v = ref_thr, lty = 2, col = "red")
lines(thr, ari, lwd = 2)
par(mfrow = c(1, 1))
dev.off()

## ---------------------------------------------------------------------------
## 6. Clonal groups at the chosen threshold
## ---------------------------------------------------------------------------
THRESHOLD <- ref_thr # override manually if the curves suggest
THRESHOLD <- 30
grp   <- cutree(hc, h = THRESHOLD)
multi <- names(table(grp)[table(grp) >= 2])

cg <- data.frame(Strain = names(grp), group_raw = as.character(grp),
                 stringsAsFactors = FALSE)
cg <- cg[cg$group_raw %in% multi, ]

if (nrow(cg)) {
  ord <- names(sort(table(cg$group_raw), decreasing = TRUE))
  cg$clonal_group <- factor(cg$group_raw, levels = ord,
                            labels = paste0("CG", seq_along(ord)))
  m <- md[match(cg$Strain, md$Strain), ]
  cg$subcluster <- m$subcluster; cg$epidemic <- m$epidemic
  cg$Site <- m$Site; cg$Host <- m$Host
  cg <- cg[order(cg$clonal_group), c("clonal_group", "Strain", "subcluster",
                                     "epidemic", "Site", "Host")]
  
  cg_summary <- cg %>%
    group_by(clonal_group) %>%
    summarise(n          = n(),
              subcluster = paste(unique(subcluster), collapse = "; "),
              epidemic   = paste(unique(epidemic),   collapse = "; "),
              sites      = paste(sort(unique(Site)), collapse = ", "),
              hosts      = paste(sort(unique(Host)), collapse = ", "),
              max_snp    = max(as.dist(d[Strain, Strain])),
              .groups = "drop")
  
  write.csv(cg,         "Results/clonal_groups.csv",        row.names = FALSE)
  write.csv(cg_summary, "Results/clonal_group_summary.csv", row.names = FALSE)
  
  cat(sprintf("\n%d clonal groups at %d SNPs covering %d isolates\n",
              nrow(cg_summary), THRESHOLD, nrow(cg)))
  print(as.data.frame(cg_summary))
  
  # Do groups nest cleanly inside lineages?
  straddle <- cg_summary[grepl(";", cg_summary$subcluster), ]
  if (nrow(straddle)) {
    cat("\nWARNING: groups spanning lineages (single-linkage chaining?):\n")
    print(as.data.frame(straddle))
  } else {
    cat("\nAll clonal groups nest within a single lineage.\n")
  }
  
  # Identical / near-identical pairs: resampling or dispersal?
  near <- pairs[pairs$dist <= 10, ]
  if (nrow(near)) {
    near$site_a <- md$Site[match(near$a, md$Strain)]
    near$site_b <- md$Site[match(near$b, md$Strain)]
    near$host_a <- md$Host[match(near$a, md$Strain)]
    near$host_b <- md$Host[match(near$b, md$Strain)]
    near$same_site <- near$site_a == near$site_b
    cat("\nnear-identical pairs (<=10 SNPs):",
        sum(near$same_site), "same site,", sum(!near$same_site), "cross-site\n")
    write.csv(near, "Results/near_identical_pairs.csv", row.names = FALSE)
  }
  lookup <- setNames(as.character(cg$clonal_group), cg$Strain)
} else {
  cat("\nNo multi-isolate groups at", THRESHOLD, "SNPs.\n")
  lookup <- character(0)
}

## ---------------------------------------------------------------------------
## 7. Minimum spanning network
## ---------------------------------------------------------------------------
gi <- DNAbin2genind(dna_common)
gi <- gi[ids, ]
strata(gi) <- md[, c("Site", "Host", "epidemic", "subcluster")]

d_dist <- as.dist(d)

build_msn <- function(gi, strat, cols) {
  setPop(gi) <- strat
  pal <- function(n) unname(cols[popNames(gi)])
  list(gi = gi, msn = poppr.msn(gi, d_dist, palette = pal,
                                showplot = FALSE, include.ties = TRUE))
}

sub_msn <- build_msn(gi, ~subcluster, clustercolors)
epi_msn <- build_msn(gi, ~epidemic,  epicolors)

g     <- sub_msn$msn$graph
g_epi <- epi_msn$msn$graph
stopifnot(vcount(g) == vcount(g_epi))

node_style <- function(graph) {
  pies <- V(graph)$pie; pcol <- V(graph)$pie.color
  list(shape = ifelse(lengths(pies) > 1, "pie", "circle"),
       col   = sapply(seq_along(pies),
                      function(i) pcol[[i]][which.max(pies[[i]])]),
       pie   = pies, pcol = pcol)
}
s_sub <- node_style(g)
s_epi <- node_style(g_epi)

# Map nodes -> clonal group label (a node may hold several identical strains)
node_names   <- as.character(V(g)$name)
node_strains <- strsplit(node_names, "[|,;]\\s*")
node_lab <- sapply(node_strains, function(s) {
  gs <- unique(na.omit(lookup[trimws(s)]))
  if (!length(gs)) NA_character_ else paste(gs, collapse = "/")
})
cat(sprintf("\n%d / %d nodes carry a clonal-group label\n",
            sum(!is.na(node_lab)), vcount(g)))

set.seed(SEED)
lay <- layout_with_lgl(g)

base_size <- sqrt(V(g)$size) * 4
ring      <- 1.5

pdf("Results/04_MSN_donut.pdf", width = 12, height = 12)
par(mar = c(0, 0, 0, 0))

# edges + outer ring = MLSA haplotype
plot(g, layout = lay,
     vertex.shape = s_epi$shape, vertex.color = s_epi$col,
     vertex.pie = s_epi$pie, vertex.pie.color = s_epi$pcol,
     vertex.size = base_size * ring, vertex.frame.color = "black",
     vertex.label = NA,
     edge.color = E(g)$color, edge.width = 2,
     edge.label = round(E(g)$weight), edge.label.cex = 0.7,
     edge.label.color = "blue", edge.label.family = "Helvetica")

# inner disc = lineage, labelled with clonal group
plot(g, layout = lay, add = TRUE,
     vertex.shape = s_sub$shape, vertex.color = s_sub$col,
     vertex.pie = s_sub$pie, vertex.pie.color = s_sub$pcol,
     vertex.size = base_size, vertex.frame.color = "white",
     vertex.label = node_lab, vertex.label.cex = 0.55,
     vertex.label.color = "black", vertex.label.font = 2,
     vertex.label.dist = 0, edge.color = NA)

legend("topleft", title = "Lineage (fill)", legend = names(clustercolors),
       pt.bg = clustercolors, pch = 21, pt.cex = 2, bty = "n")
legend("bottomleft", title = "MLSA haplotype (ring)", legend = names(epicolors),
       col = epicolors, pch = 1, pt.lwd = 5, pt.cex = 2.5, bty = "n")
dev.off()

## ---------------------------------------------------------------------------
## 8. Session record
## ---------------------------------------------------------------------------
writeLines(c(
  sprintf("alignment      : %s", FASTA),
  sprintf("isolates       : %d", length(ids)),
  sprintf("variable sites : %d", ncol(dna_sub)),
  sprintf("common sites   : %d (%.1f%%)", sum(keep), 100 * mean(keep)),
  sprintf("masked overall : %.1f%%", 100 * mean(bad)),
  sprintf("threshold      : %d SNPs", THRESHOLD),
  sprintf("ARI>=0.9 window: %d - %d SNPs", min(stable), max(stable)),
  sprintf("clonal groups  : %d", length(multi))
), "Results/run_summary.txt")

cat("\nDone. See Results/\n")