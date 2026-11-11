#!/usr/bin/env Rscript
# Compare rebuilt bac120 trees with the shipped tree (analyses-ibex/12_phylo_trait/aquatic_bac120.tree).
# Usage: Rscript 11_compare_trees.R <PKG_ROOT> <results/phylogeny dir>
# Writes tree_comparison.tsv (RF distances, shared bipartitions) and clade_monophyly.tsv
# (monophyly of every GTDB class and named genus with >= 2 genomes, of every dRep SGC with >= 2
# members, and of the replicon-carrying Allorhizobium SC_134 trio) in the results directory.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
pkg <- normalizePath(args[1]); out <- normalizePath(args[2])
suppressPackageStartupMessages({library(ape); library(phangorn)})

shipped <- read.tree(file.path(pkg, "analyses-ibex/12_phylo_trait/aquatic_bac120.tree"))
cand <- c(rebuilt_lg_gamma = "rebuilt_lg_gamma.tree", rebuilt_wag_cat = "rebuilt_wag_cat.tree",
          shippedmsa_lg_gamma = "shippedmsa_lg_gamma.tree")
trees <- list(shipped = shipped)
for (n in names(cand)) { f <- file.path(out, cand[[n]]); if (file.exists(f)) trees[[n]] <- read.tree(f) }

# Unrooted comparison on the full tip set; collapse branches of length 0 and with SH-like support < 0
# is not done: FastTree resolves every node, so the raw bipartitions are compared, and separately only
# bipartitions with SH-like support >= 0.9 in both trees.
splits_of <- function(tr, min_support = NULL) {
  tr <- unroot(tr)
  if (!is.null(min_support)) {
    sup <- suppressWarnings(as.numeric(tr$node.label))
    keep <- which(!is.na(sup) & sup >= min_support) + Ntip(tr)
    tr2 <- tr; tr2$edge.length <- rep(1, nrow(tr$edge))
    drop_edges <- which(!(tr$edge[, 2] %in% c(seq_len(Ntip(tr)), keep)))
    tr2$edge.length[drop_edges] <- 0
    tr <- di2multi(tr2, tol = 1e-12)
  }
  ps <- as.splits(tr)
  ps <- ps[lengths(ps) > 1 & lengths(ps) < Ntip(tr) - 1]
  labs <- attr(ps, "labels")
  key <- vapply(ps, function(s) { a <- sort(labs[s]); b <- sort(setdiff(labs, labs[s]));
    if (a[1] < b[1]) paste(a, collapse = ",") else paste(b, collapse = ",") }, "")
  unique(key)
}
rows <- list()
s0 <- splits_of(shipped); s0h <- splits_of(shipped, 0.9)
for (n in setdiff(names(trees), "shipped")) {
  t1 <- trees[[n]]
  stopifnot(setequal(t1$tip.label, shipped$tip.label))
  s1 <- splits_of(t1); s1h <- splits_of(t1, 0.9)
  rf <- RF.dist(unroot(shipped), unroot(t1), normalize = FALSE)
  nrf <- RF.dist(unroot(shipped), unroot(t1), normalize = TRUE)
  rows[[n]] <- data.frame(tree = n, n_tips = Ntip(t1), splits_shipped = length(s0), splits_rebuilt = length(s1),
    shared_splits = length(intersect(s0, s1)), RF = rf, normalized_RF = round(nrf, 4),
    shipped_splits_SH90 = length(s0h), rebuilt_splits_SH90 = length(s1h),
    shared_SH90 = length(intersect(s0h, s1h)),
    SH90_shipped_absent_in_rebuilt = sum(!(s0h %in% s1)),
    identical_topology = isTRUE(all.equal.phylo(unroot(shipped), unroot(t1), use.edge.length = FALSE)))
}
cmp <- do.call(rbind, rows)
write.table(cmp, file.path(out, "tree_comparison.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Clade memberships: classes, named genera and SGCs from the package evidence tables.
meta <- read.delim(file.path(pkg, "provenance/evidence/genome-metadata.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
gf <- read.delim(file.path(pkg, "data/genome_files.tsv"), stringsAsFactors = FALSE)
key_of <- setNames(gf$catalog_key, gf$genome_id)
tax <- strsplit(meta[["GTDB classification"]], ";")
rank_of <- function(p) vapply(tax, function(x) { v <- x[startsWith(x, p)]; if (length(v)) sub(p, "", v[1]) else "" }, "")
meta$key <- key_of[meta$GenomeID]
groups <- list()
for (cl in unique(rank_of("c__"))) groups[[paste0("class:", cl)]] <- meta$key[rank_of("c__") == cl]
gen <- rank_of("g__")
for (g in unique(gen[gen != ""])) groups[[paste0("genus:", g)]] <- meta$key[gen == g]
dr <- read.csv(file.path(pkg, "provenance/evidence/drep-clusters.csv"), stringsAsFactors = FALSE)
cw <- read.delim(file.path(pkg, "provenance/evidence/crosswalk.tsv"), stringsAsFactors = FALSE)
dr$key <- sub("\\.fa$", "", dr$genome)
if (!all(dr$key %in% gf$catalog_key)) {
  # dRep genome names are crosswalk catalogue keys; map through the evidence crosswalk when needed
  m <- setNames(cw$catalog_key, sub("\\.fa$", "", cw[[1]]))
  dr$key <- ifelse(dr$key %in% gf$catalog_key, dr$key, m[dr$key])
}
for (sc in unique(dr$secondary_cluster)) groups[[paste0("SGC:", sc)]] <- dr$key[dr$secondary_cluster == sc]
groups[["replicon:SC_134_trio"]] <- key_of[c("MR60-2", "MR60-28", "EQ60_MAG03")]
groups <- groups[vapply(groups, function(g) length(g) >= 2 && length(g) < Ntip(shipped) - 1, TRUE)]

mono <- function(tr, tips) {
  tr <- midpoint(multi2di(tr))
  is.monophyletic(tr, tips) || is.monophyletic(unroot(tr), tips)
}
mrows <- lapply(names(groups), function(g) {
  tips <- intersect(groups[[g]], shipped$tip.label)
  r <- data.frame(group = g, n = length(tips), shipped = mono(shipped, tips))
  for (n in setdiff(names(trees), "shipped")) r[[n]] <- mono(trees[[n]], tips)
  r
})
mt <- do.call(rbind, mrows)
write.table(mt, file.path(out, "clade_monophyly.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(cmp)
for (n in setdiff(names(trees), "shipped")) {
  d <- mt[mt$shipped != mt[[n]], c("group", "n", "shipped", n)]
  cat("\nclades whose monophyly differs, shipped vs", n, ":", nrow(d), "\n"); if (nrow(d)) print(d)
}
cat("\nmonophyletic in shipped tree:", sum(mt$shipped), "of", nrow(mt), "groups\n")
