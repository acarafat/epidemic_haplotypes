# Figure S1: host range of chromosomal haplotypes
# Taken from epidemic_haplotypes-main/src/dominant_haplotype_bootstrap.R,
# lines 1011-1082, with paths updated, se() included and the P value computed.
#
# install.packages(c("ggplot2", "cowplot"))
library(ggplot2)
library(cowplot)

base      <- "."
meta_file <- file.path(base, "data/meta/meta_all.csv")
out_file  <- file.path(base, "Results/FigS1.pdf")

font <- "Arial"
se   <- function(x) sd(x) / sqrt(length(x))
meta <- read.csv(meta_file)

# A. Number of host species per chromosomal haplotype (all sites)
host_count <- rowSums(table(meta$CHR_haplotype, meta$Host) != 0)

p0 <- ggplot(data.frame(hosts = host_count), aes(hosts, after_stat(density))) +
  geom_histogram(binwidth = 1, fill = "blue", colour = "black", alpha = 0.5, linewidth = 0.3) +
  scale_x_continuous(breaks = 1:7) +
  labs(x = "Number of host species", y = "Proportion of haplotypes",
       title = "A. Host range distribution of chromosomal haplotypes")

# B. Host range by dominance (only sites where two or more hosts were sampled)
dominant <- c("K1_R1_I1_G1", "K1_R1_I3_G1", "K1_R3_I1_G1",
              "K21_R23_I55_G4", "K18_R1_I1_G1", "K1_R1_I6_G1")

hosts_per_site <- rowSums(table(meta$Site, meta$Host) != 0)
meta_sub <- meta[meta$Site %in% names(hosts_per_site)[hosts_per_site >= 2], ]

stat <- data.frame(hosts = rowSums(table(meta_sub$CHR_haplotype, meta_sub$Host) != 0))
stat$type <- ifelse(rownames(stat) %in% dominant, "Dominant", "Non-dominant")

test <- t.test(hosts ~ type, data = stat, var.equal = TRUE)   # Student's t-test
print(test)

bars <- data.frame(type = c("Dominant", "Non-dominant"),
                   mean = as.numeric(tapply(stat$hosts, stat$type, mean)),
                   se   = as.numeric(tapply(stat$hosts, stat$type, se)),
                   n    = as.numeric(table(stat$type)))
print(bars)

# e.g. italic(P) == 7.67 %*% 10^-9
expo    <- floor(log10(test$p.value))
p_label <- sprintf("italic(P) == '%.2f' %%*%% 10^%d", test$p.value / 10^expo, expo)

p1 <- ggplot(bars, aes(type, mean)) +
  geom_col(colour = "black", fill = "blue", alpha = 0.5, linewidth = 0.3) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2, linewidth = 0.3) +
  annotate("text", x = 2, y = 3, label = p_label, parse = TRUE, size = 2.8, family = font) +
  scale_x_discrete(labels = sprintf("%s\n(n = %d)", bars$type, as.integer(bars$n))) +
  labs(x = "Haplotype type", y = "Mean host range (\u00b1SE)", title = "B. Host range by dominance")

style <- theme_bw(base_size = 8, base_family = font) +
  theme(plot.title = element_text(size = 9), axis.text = element_text(size = 7, colour = "black"))

fig <- plot_grid(p0 + style, p1 + style, align = "h", axis = "tb", ncol = 2, rel_widths = c(6, 4.5))

# If cairo_pdf fails on a Mac, install XQuartz or remove the device argument
ggsave(out_file, fig, width = 7.2, height = 3, device = cairo_pdf)
