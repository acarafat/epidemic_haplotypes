##################
# MSN Donut plot #
##################
library(poppr)
library(igraph)
library(ape)

locationcolors <- c("BMR"='#B03060', "UCR"='darkorange3', "MOT"="#CD1076", "SDM"="lightsalmon", "CLA"="dodgerblue",
                    "ANZ"="orange", "YUC"="deepskyblue", "WHT"="dodgerblue4", "GUA"="springgreen", "GP"="#FFD700",
                    "PIS"="#A020F0", "HR"="burlywood1",  "BCR"="#6A5ACD", "SR"='#FF3020',  "SCI"="turquoise1",
                    "MLR"="slategray1", "GOR"="#FF1493")

hostcolors <- c("A. heermannii"= "#E69F00",  "A. parviflorus"= "#56B4E9",  "A. strigosus"  = "#009E73",
                "A. americanus"= "#F0E442",   "A. argophyllus var. niveus"= "dodgerblue4",
                "A. dendroideus var. dendroideus" = "#D55E00", "A. glaber"= "#CC79A7",
                "A. grandiflorus var. grandiflorus"="turquoise1", "A. niveus"="#6A5ACD")

# ---- Data ----
chr.popdataset     <- read.dna('data/core_gene_alignments/chr_107_gene.aln.fasta', format = "fasta")
chr.popdataset.gi0 <- DNAbin2genind(chr.popdataset)

# Subset to B. canariense
meta <- read.table('data/meta/meta_ncbi_ani.csv', sep = ',', header = TRUE)
canariense <- meta[which(meta$ani.spp == 2), ]$Strain
chr.popdataset.gi <- chr.popdataset.gi0[which(indNames(chr.popdataset.gi0) %in% canariense), ]

# Match metadata order to the genind
meta <- meta[meta$Strain %in% indNames(chr.popdataset.gi), ]
meta <- meta[match(indNames(chr.popdataset.gi), meta$Strain), ]
stopifnot(identical(meta$Strain, indNames(chr.popdataset.gi)))

strata(chr.popdataset.gi) <- meta[, c('Site', 'Host')]

# Catch any Site/Host value without a color before plotting
missing_site <- setdiff(unique(meta$Site), names(locationcolors))
missing_host <- setdiff(unique(meta$Host), names(hostcolors))
if (length(missing_site)) stop("No color for Site: ", paste(missing_site, collapse = ", "))
if (length(missing_host)) stop("No color for Host: ", paste(missing_host, collapse = ", "))

# ---- Build the MSN once per stratum (same topology, different pie composition) ----
build_msn <- function(gi, strat, cols) {
  setPop(gi) <- strat
  pal <- function(n) unname(cols[popNames(gi)])   # colors in population order
  d <- diss.dist(gi, percent = FALSE, mat = FALSE)
  list(gi = gi, msn = poppr.msn(gi, d, palette = pal,
                                showplot = FALSE, include.ties = TRUE))
}

host <- build_msn(chr.popdataset.gi, ~Host, hostcolors)
site <- build_msn(chr.popdataset.gi, ~Site, locationcolors)

g <- host$msn$graph
g_site <- site$msn$graph
stopifnot(vcount(g) == vcount(g_site), identical(V(g)$size, V(g_site)$size))

# Use poppr's per-node colors (already matched to the non-zero slices)
node_style <- function(graph) {
  pies <- V(graph)$pie
  pcol <- V(graph)$pie.color
  list(shape = ifelse(lengths(pies) > 1, "pie", "circle"),
       col   = sapply(seq_along(pies), function(i) pcol[[i]][which.max(pies[[i]])]),
       pie   = pies,
       pcol  = pcol)
}
s_host <- node_style(g)
s_site <- node_style(g_site)

# Legends: only the levels actually present in this subset
host_present <- hostcolors[names(hostcolors) %in% popNames(host$gi)]
site_present <- locationcolors[names(locationcolors) %in% popNames(site$gi)]

set.seed(69)
lay <- layout_with_lgl(g)

base_size <- sqrt(V(g)$size) * 4   # tweak overall node size
ring      <- 1.5                   # outer ring / inner disc ratio

pdf("Results/msn_canariense_host_x_site.pdf", width = 10, height = 10)
par(mar = c(0, 0, 0, 0))

# Layer 1: edges + outer ring = Site
plot(g, layout = lay,
     vertex.shape = s_site$shape, vertex.color = s_site$col,
     vertex.pie = s_site$pie, vertex.pie.color = s_site$pcol,
     vertex.size = base_size * ring, vertex.frame.color = "black",
     vertex.label = NA,
     edge.color = E(g)$color, edge.width = 2,
     edge.label = E(g)$weight, edge.label.cex = 1, edge.label.font = 1,
     edge.label.color = "blue", edge.label.family = "Helvetica")

# Layer 2: inner disc = Host (edges hidden, same layout)
plot(g, layout = lay, add = TRUE,
     vertex.shape = s_host$shape, vertex.color = s_host$col,
     vertex.pie = s_host$pie, vertex.pie.color = s_host$pcol,
     vertex.size = base_size, vertex.frame.color = "white",
     vertex.label = NA, edge.color = NA)

legend("topleft", title = "Host (fill)", legend = names(host_present),
       pt.bg = host_present, pch = 21, pt.cex = 2, bty = "n", text.font = 3)
legend("topright", title = "Site (ring)", legend = names(site_present),
       col = site_present, pch = 1, lwd = 0, pt.lwd = 5, pt.cex = 2.5, bty = "n")
dev.off()



#########################
# Subset to Other Brady #
#########################
meta <- read.table('data/meta/meta_ncbi_ani.csv', sep=',', header = T)
canariense <- meta[which(meta$ani.spp == 2),]$Strain
not_canariense <- meta[which(meta$ani.spp != 2),]$Strain

# Subset to other than B. canariense
chr.popdataset.gi <- chr.popdataset.gi0[which(indNames(chr.popdataset.gi0) %in% not_canariense), ]

# Match metadata order to the genind
meta <- meta[meta$Strain %in% indNames(chr.popdataset.gi), ]
meta <- meta[match(indNames(chr.popdataset.gi), meta$Strain), ]
stopifnot(identical(meta$Strain, indNames(chr.popdataset.gi)))

strata(chr.popdataset.gi) <- meta[, c('Site', 'Host')]

# Catch any Site/Host value without a color before plotting
missing_site <- setdiff(unique(meta$Site), names(locationcolors))
missing_host <- setdiff(unique(meta$Host), names(hostcolors))
if (length(missing_site)) stop("No color for Site: ", paste(missing_site, collapse = ", "))
if (length(missing_host)) stop("No color for Host: ", paste(missing_host, collapse = ", "))

# ---- Build the MSN once per stratum (same topology, different pie composition) ----
build_msn <- function(gi, strat, cols) {
  setPop(gi) <- strat
  pal <- function(n) unname(cols[popNames(gi)])   # colors in population order
  d <- diss.dist(gi, percent = FALSE, mat = FALSE)
  list(gi = gi, msn = poppr.msn(gi, d, palette = pal,
                                showplot = FALSE, include.ties = TRUE))
}

host <- build_msn(chr.popdataset.gi, ~Host, hostcolors)
site <- build_msn(chr.popdataset.gi, ~Site, locationcolors)

g <- host$msn$graph
g_site <- site$msn$graph

stopifnot(vcount(g) == vcount(g_site), identical(V(g)$size, V(g_site)$size))

# Use poppr's per-node colors (already matched to the non-zero slices)
node_style <- function(graph) {
  pies <- V(graph)$pie
  pcol <- V(graph)$pie.color
  list(shape = ifelse(lengths(pies) > 1, "pie", "circle"),
       col   = sapply(seq_along(pies), function(i) pcol[[i]][which.max(pies[[i]])]),
       pie   = pies,
       pcol  = pcol)
}
s_host <- node_style(g)
s_site <- node_style(g_site)

# Legends: only the levels actually present in this subset
host_present <- hostcolors[names(hostcolors) %in% popNames(host$gi)]
site_present <- locationcolors[names(locationcolors) %in% popNames(site$gi)]

set.seed(69)
lay <- layout_with_lgl(g)

base_size <- sqrt(V(g)$size) * 4   # tweak overall node size
ring      <- 1.5                   # outer ring / inner disc ratio

pdf("Results/msn_non_canariense_host_x_site.pdf", width = 10, height = 10)
par(mar = c(0, 0, 0, 0))

# Layer 1: edges + outer ring = Site
plot(g, layout = lay,
     vertex.shape = s_site$shape, vertex.color = s_site$col,
     vertex.pie = s_site$pie, vertex.pie.color = s_site$pcol,
     vertex.size = base_size * ring, vertex.frame.color = "black",
     vertex.label = NA,
     edge.color = E(g)$color, edge.width = 2,
     edge.label = E(g)$weight, edge.label.cex = 1, edge.label.font = 0.5,
     edge.label.color = "blue", edge.label.family = "Helvetica")

# Layer 2: inner disc = Host (edges hidden, same layout)
plot(g, layout = lay, add = TRUE,
     vertex.shape = s_host$shape, vertex.color = s_host$col,
     vertex.pie = s_host$pie, vertex.pie.color = s_host$pcol,
     vertex.size = base_size, vertex.frame.color = "white",
     vertex.label = NA, edge.color = NA)

legend("topleft", title = "Host (fill)", legend = names(host_present),
       pt.bg = host_present, pch = 21, pt.cex = 2, bty = "n", text.font = 3)
legend("topright", title = "Site (ring)", legend = names(site_present),
       col = site_present, pch = 1, lwd = 0, pt.lwd = 5, pt.cex = 2.5, bty = "n")
dev.off()

#############
# Sym Groups#
#############

sym.popdataset <- read.dna('data/core_gene_alignments/sym_concat.fasta', format = "fasta")
sym.popdataset.gi0 <- DNAbin2genind(sym.popdataset)


meta <- read.table('data/meta/meta_ncbi_ani.csv', sep=',', header = T)
canariense <- meta[which(meta$ani.spp == 2),]$Strain
not_canariense <- meta[which(meta$ani.spp != 2),]$Strain

# Subset to other than B. canariense
sym.popdataset.gi <- sym.popdataset.gi0[which(indNames(sym.popdataset.gi0) %in% canariense), ]

# Match metadata order to the genind
meta <- meta[meta$Strain %in% indNames(sym.popdataset.gi), ]
meta <- meta[match(indNames(sym.popdataset.gi), meta$Strain), ]
stopifnot(identical(meta$Strain, indNames(sym.popdataset.gi)))

strata(sym.popdataset.gi) <- meta[, c('Site', 'Host')]

# Catch any Site/Host value without a color before plotting
missing_site <- setdiff(unique(meta$Site), names(locationcolors))
missing_host <- setdiff(unique(meta$Host), names(hostcolors))
if (length(missing_site)) stop("No color for Site: ", paste(missing_site, collapse = ", "))
if (length(missing_host)) stop("No color for Host: ", paste(missing_host, collapse = ", "))

# ---- Build the MSN once per stratum (same topology, different pie composition) ----
build_msn <- function(gi, strat, cols) {
  setPop(gi) <- strat
  pal <- function(n) unname(cols[popNames(gi)])   # colors in population order
  d <- diss.dist(gi, percent = FALSE, mat = FALSE)
  list(gi = gi, msn = poppr.msn(gi, d, palette = pal,
                                showplot = FALSE, include.ties = TRUE))
}

host <- build_msn(sym.popdataset.gi, ~Host, hostcolors)
site <- build_msn(sym.popdataset.gi, ~Site, locationcolors)

g <- host$msn$graph
g_site <- site$msn$graph

stopifnot(vcount(g) == vcount(g_site), identical(V(g)$size, V(g_site)$size))

# Use poppr's per-node colors (already matched to the non-zero slices)
node_style <- function(graph) {
  pies <- V(graph)$pie
  pcol <- V(graph)$pie.color
  list(shape = ifelse(lengths(pies) > 1, "pie", "circle"),
       col   = sapply(seq_along(pies), function(i) pcol[[i]][which.max(pies[[i]])]),
       pie   = pies,
       pcol  = pcol)
}
s_host <- node_style(g)
s_site <- node_style(g_site)

# Legends: only the levels actually present in this subset
host_present <- hostcolors[names(hostcolors) %in% popNames(host$gi)]
site_present <- locationcolors[names(locationcolors) %in% popNames(site$gi)]

set.seed(69)
lay <- layout_with_lgl(g)

base_size <- sqrt(V(g)$size) * 4   # tweak overall node size
ring      <- 1.5                   # outer ring / inner disc ratio

pdf("Results/msn_sym_non_canariense_host_x_site.pdf", width = 10, height = 10)
par(mar = c(0, 0, 0, 0))

# Layer 1: edges + outer ring = Site
plot(g, layout = lay,
     vertex.shape = s_site$shape, vertex.color = s_site$col,
     vertex.pie = s_site$pie, vertex.pie.color = s_site$pcol,
     vertex.size = base_size * ring, vertex.frame.color = "black",
     vertex.label = NA,
     edge.color = E(g)$color, edge.width = 2,
     edge.label = E(g)$weight, edge.label.cex = 1, edge.label.font = 0.5,
     edge.label.color = "blue", edge.label.family = "Helvetica")

# Layer 2: inner disc = Host (edges hidden, same layout)
plot(g, layout = lay, add = TRUE,
     vertex.shape = s_host$shape, vertex.color = s_host$col,
     vertex.pie = s_host$pie, vertex.pie.color = s_host$pcol,
     vertex.size = base_size, vertex.frame.color = "white",
     vertex.label = NA, edge.color = NA)

legend("topleft", title = "Host (fill)", legend = names(host_present),
       pt.bg = host_present, pch = 21, pt.cex = 2, bty = "n", text.font = 3)
legend("topright", title = "Site (ring)", legend = names(site_present),
       col = site_present, pch = 1, lwd = 0, pt.lwd = 5, pt.cex = 2.5, bty = "n")
dev.off()


#########################
# Subset to Other Brady #
#########################

meta <- read.table('data/meta/meta_ncbi_ani.csv', sep=',', header = T)
canariense <- meta[which(meta$ani.spp == 2),]$Strain
not_canariense <- meta[which(meta$ani.spp != 2),]$Strain

# Subset to other than B. canariense
sym.popdataset.gi <- sym.popdataset.gi0[which(indNames(sym.popdataset.gi0) %in% not_canariense), ]

# Match metadata order to the genind
meta <- meta[meta$Strain %in% indNames(sym.popdataset.gi), ]
meta <- meta[match(indNames(sym.popdataset.gi), meta$Strain), ]
stopifnot(identical(meta$Strain, indNames(sym.popdataset.gi)))

strata(sym.popdataset.gi) <- meta[, c('Site', 'Host')]

# Catch any Site/Host value without a color before plotting
missing_site <- setdiff(unique(meta$Site), names(locationcolors))
missing_host <- setdiff(unique(meta$Host), names(hostcolors))
if (length(missing_site)) stop("No color for Site: ", paste(missing_site, collapse = ", "))
if (length(missing_host)) stop("No color for Host: ", paste(missing_host, collapse = ", "))

# ---- Build the MSN once per stratum (same topology, different pie composition) ----
build_msn <- function(gi, strat, cols) {
  setPop(gi) <- strat
  pal <- function(n) unname(cols[popNames(gi)])   # colors in population order
  d <- diss.dist(gi, percent = FALSE, mat = FALSE)
  list(gi = gi, msn = poppr.msn(gi, d, palette = pal,
                                showplot = FALSE, include.ties = TRUE))
}

host <- build_msn(sym.popdataset.gi, ~Host, hostcolors)
site <- build_msn(sym.popdataset.gi, ~Site, locationcolors)

g <- host$msn$graph
g_site <- site$msn$graph

stopifnot(vcount(g) == vcount(g_site), identical(V(g)$size, V(g_site)$size))

# Use poppr's per-node colors (already matched to the non-zero slices)
node_style <- function(graph) {
  pies <- V(graph)$pie
  pcol <- V(graph)$pie.color
  list(shape = ifelse(lengths(pies) > 1, "pie", "circle"),
       col   = sapply(seq_along(pies), function(i) pcol[[i]][which.max(pies[[i]])]),
       pie   = pies,
       pcol  = pcol)
}
s_host <- node_style(g)
s_site <- node_style(g_site)

# Legends: only the levels actually present in this subset
host_present <- hostcolors[names(hostcolors) %in% popNames(host$gi)]
site_present <- locationcolors[names(locationcolors) %in% popNames(site$gi)]

set.seed(69)
lay <- layout_with_lgl(g)

base_size <- sqrt(V(g)$size) * 4   # tweak overall node size
ring      <- 1.5                   # outer ring / inner disc ratio

pdf("Results/msn_sym_non_canariense_host_x_site.pdf", width = 10, height = 10)
par(mar = c(0, 0, 0, 0))

# Layer 1: edges + outer ring = Site
plot(g, layout = lay,
     vertex.shape = s_site$shape, vertex.color = s_site$col,
     vertex.pie = s_site$pie, vertex.pie.color = s_site$pcol,
     vertex.size = base_size * ring, vertex.frame.color = "black",
     vertex.label = NA,
     edge.color = E(g)$color, edge.width = 2,
     edge.label = E(g)$weight, edge.label.cex = 1, edge.label.font = 0.5,
     edge.label.color = "blue", edge.label.family = "Helvetica")

# Layer 2: inner disc = Host (edges hidden, same layout)
plot(g, layout = lay, add = TRUE,
     vertex.shape = s_host$shape, vertex.color = s_host$col,
     vertex.pie = s_host$pie, vertex.pie.color = s_host$pcol,
     vertex.size = base_size, vertex.frame.color = "white",
     vertex.label = NA, edge.color = NA)

legend("topleft", title = "Host (fill)", legend = names(host_present),
       pt.bg = host_present, pch = 21, pt.cex = 2, bty = "n", text.font = 3)
legend("topright", title = "Site (ring)", legend = names(site_present),
       col = site_present, pch = 1, lwd = 0, pt.lwd = 5, pt.cex = 2.5, bty = "n")
dev.off()
