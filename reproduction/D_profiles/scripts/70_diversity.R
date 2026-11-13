#!/usr/bin/env Rscript
# Alpha diversity (Table S5), Bray-Curtis variance partition and unweighted UniFrac ordination with envfit (Fig. S3)
# of the eight ES amplicon libraries. usage: Rscript 70_diversity.R   (run from reproduction/D_profiles)
suppressPackageStartupMessages({library(vegan); library(ape); library(phangorn)})
set.seed(20261012)
res <- "results"
name <- c(S59_MR_MD1="59-MR-MD1", S59_MR_MD2="59-MR-MD2", S59_MR_SRR1="59-MR-SR1", S59_MR_WR1="59-MR-WR1", S59_MR_WR2="59-MR-WR2",
          S60_MR_BF1="60-MR-BF1", S60_MR_MD2="60-MR-MD2", S60_MR_WR1="60-MR-WR1")
hab <- c("59-MR-WR1"="Surface water", "59-MR-WR2"="Surface water", "59-MR-MD1"="Sediment", "59-MR-MD2"="Sediment", "59-MR-SR1"="Shoreline soil",
         "60-MR-WR1"="Surface water", "60-MR-MD2"="Sediment", "60-MR-BF1"="Biofilm")
a <- read.delim(file.path(res, "ampliseq/ASV_table.tsv"), row.names = 1, check.names = FALSE)
m <- t(as.matrix(a)); rownames(m) <- name[rownames(m)]; m <- m[names(hab), ]
site <- factor(ifelse(grepl("^59", rownames(m)), "Site 59", "Site 60")); habitat <- factor(hab)
depth <- min(rowSums(m)); r <- rrarefy(m, depth)
est <- estimateR(r)
s5 <- data.frame(sample = rownames(m), site = site, microhabitat = hab, shannon_ln = round(vegan::diversity(r), 3), simpson = round(vegan::diversity(r, "simpson"), 3),
                 chao1 = round(est["S.chao1", ], 2), asv_richness = specnumber(r), nonchimeric_reads = rowSums(m))
write.table(s5, file.path(res, "table_s5.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# Bray-Curtis on relative abundances: site, then microhabitat within site
rel <- m / rowSums(m); bc <- vegdist(rel, "bray")
ad <- adonis2(bc ~ site + habitat, permutations = 999, by = "terms")
pb <- cmdscale(bc, k = 2, eig = TRUE); eb <- pb$eig[pb$eig > 0] / sum(pb$eig[pb$eig > 0])
write.table(data.frame(sample = rownames(m), PCo1 = round(pb$points[, 1], 4), PCo2 = round(pb$points[, 2], 4)), file.path(res, "bray_pcoa.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
stats <- data.frame(quantity = c("rarefaction_depth", "bray_R2_site", "bray_R2_microhabitat", "bray_PCo1_percent", "bray_PCo2_percent"),
                    value = c(depth, round(ad$R2[1], 3), round(ad$R2[2], 3), round(100 * eb[1], 1), round(100 * eb[2], 1)))
# unweighted UniFrac of the six submerged water and sediment samples
tr <- midpoint(read.tree(file.path(res, "ASV_tree.nwk")))
six <- c("59-MR-WR1", "59-MR-WR2", "59-MR-MD1", "59-MR-MD2", "60-MR-WR1", "60-MR-MD2")
p <- r[six, ] > 0; p <- p[, colSums(p) > 0]; tr <- keep.tip(tr, colnames(p)); tr <- reorder(tr, "postorder")
nt <- Ntip(tr); has <- matrix(FALSE, nrow = nt + tr$Nnode, ncol = length(six))
has[seq_len(nt), ] <- t(p[, tr$tip.label])
for (i in seq_len(nrow(tr$edge))) has[tr$edge[i, 1], ] <- has[tr$edge[i, 1], ] | has[tr$edge[i, 2], ]
eh <- has[tr$edge[, 2], ]; len <- tr$edge.length
uf <- matrix(0, 6, 6, dimnames = list(six, six))
for (i in 1:5) for (j in (i + 1):6) uf[i, j] <- uf[j, i] <- sum(len[xor(eh[, i], eh[, j])]) / sum(len[eh[, i] | eh[, j]])
write.table(round(uf, 4), file.path(res, "unifrac_unweighted.tsv"), sep = "\t", quote = FALSE, col.names = NA)
# principal coordinates (with six samples NMDS reaches zero stress and is not unique)
nu <- cmdscale(as.dist(uf), k = 2, eig = TRUE); eu <- nu$eig[nu$eig > 0] / sum(nu$eig[nu$eig > 0])
# chemistry: waters (mg/L) and sediments (g/kg) are standardised separately before the vector fit
chem <- read.delim(file.path(res, "chemistry_six_samples.tsv"), row.names = 1)[six, ]
w <- grepl("WR", six); z <- chem
for (v in names(chem)) { z[w, v] <- as.numeric(scale(chem[w, v])); z[!w, v] <- as.numeric(scale(chem[!w, v])) }
ef <- envfit(nu$points, z, permutations = 0)
sc <- data.frame(sample = six, PCo1 = round(nu$points[, 1], 4), PCo2 = round(nu$points[, 2], 4))
write.table(sc, file.path(res, "unifrac_pcoa.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ev <- data.frame(variable = rownames(ef$vectors$arrows), PCo1 = round(ef$vectors$arrows[, 1], 4), PCo2 = round(ef$vectors$arrows[, 2], 4), r2 = round(ef$vectors$r, 3))
write.table(ev[order(-ev$r2), ], file.path(res, "unifrac_envfit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
stats <- rbind(stats, data.frame(quantity = c("unifrac_PCo1_percent", "unifrac_PCo2_percent", "unifrac_ASVs"), value = c(round(100 * eu[1], 1), round(100 * eu[2], 1), ncol(p))))
write.table(stats, file.path(res, "diversity_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(s5); print(stats); print(ev[order(-ev$r2), ])
