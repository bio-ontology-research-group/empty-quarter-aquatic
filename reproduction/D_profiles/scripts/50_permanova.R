#!/usr/bin/env Rscript
# PERMANOVA and PERMDISP on binary Jaccard distances of genus presence/absence, per site, with PCoA coordinates.
# Each specimen is profiled by all three workflows, so workflow labels are permuted within specimens (blocks);
# the number of distinct allocations is small (6^5 and 6^3), and vegan enumerates them completely.
# usage: Rscript 50_permanova.R <results_dir>
suppressPackageStartupMessages(library(vegan))
args <- commandArgs(trailingOnly = TRUE); res <- if (length(args)) args[1] else "reproduction/D_profiles/results"
d <- read.delim(file.path(res, "genus_presence.tsv"), stringsAsFactors = FALSE)
d$profile <- paste(d$method, d$sample, sep = ":")
stats <- NULL; coords <- NULL
for (site in c("S59", "S60")) {
  x <- d[d$site == site, ]
  m <- unclass(table(x$profile, x$genus)); m[m > 0] <- 1
  grp <- factor(sub(":.*", "", rownames(m)), levels = c("ES", "IC", "EC"))
  dist <- vegdist(m, method = "jaccard", binary = TRUE)
  specimen <- factor(sub(".*:", "", rownames(m)))
  stopifnot(all(table(specimen, grp) == 1))
  set.seed(20261012); a <- adonis2(dist ~ specimen + grp, by = "terms", permutations = how(blocks = specimen, nperm = 9999))
  a <- a[2, ]
  set.seed(20261012); b <- permutest(betadisper(dist, grp), permutations = 9999)
  pc <- cmdscale(dist, k = 2, eig = TRUE); ev <- pc$eig[pc$eig > 0]
  stats <- rbind(stats, data.frame(site = site, n_profiles = nrow(m), n_ES = sum(grp == "ES"), n_IC = sum(grp == "IC"),
    n_EC = sum(grp == "EC"), n_genera = ncol(m), permanova_R2 = a$R2[1], permanova_F = a$F[1], permanova_P = a$`Pr(>F)`[1],
    permdisp_F = b$tab$F[1], permdisp_P = b$tab$`Pr(>F)`[1], pcoa1_pct = 100 * ev[1] / sum(ev), pcoa2_pct = 100 * ev[2] / sum(ev),
    permutations = 9999, seed = 20261012, n_allocations = 6^nlevels(specimen)))
  coords <- rbind(coords, data.frame(site = site, profile = rownames(m), method = grp, PCoA1 = pc$points[, 1], PCoA2 = pc$points[, 2]))
}
write.table(format(stats, digits = 4), file.path(res, "permanova.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(format(coords, digits = 5), file.path(res, "pcoa_coordinates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(stats)
