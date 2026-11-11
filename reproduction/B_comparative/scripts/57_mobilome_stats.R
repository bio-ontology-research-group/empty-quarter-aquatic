#!/usr/bin/env Rscript
# Copy of analyses-ibex/13_mobilome_contrast/scripts/stats.R; the directory is the first argument.
W <- commandArgs(trailingOnly=TRUE)[1]
d <- read.delim(file.path(W,"per_genome_metrics.tsv"), stringsAsFactors=FALSE)
d$genome_size_mbp <- suppressWarnings(as.numeric(d$genome_size_mbp))
d$completeness <- suppressWarnings(as.numeric(d$completeness))
d$def_per_mbp <- d$n_defense_systems / d$genome_size_mbp

run_test <- function(df, metric, label){
  a <- df[df$site=="S59", metric]; b <- df[df$site=="S60", metric]
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  if(length(a)<3 | length(b)<3) return(NULL)
  w <- suppressWarnings(wilcox.test(a, b))
  dir <- ifelse(median(b)>median(a),"S60>S59", ifelse(median(b)<median(a),"S59>S60","equal"))
  data.frame(subset=label, metric=metric,
    n59=length(a), n60=length(b),
    median59=round(median(a),3), median60=round(median(b),3),
    mean59=round(mean(a),3), mean60=round(mean(b),3),
    W=unname(w$statistic), p_value=signif(w$p.value,4), direction=dir, stringsAsFactors=FALSE)
}

metrics <- c("n_defense_systems","n_defense_types","def_per_mbp","n_crispr_arrays","n_spacers")
res <- list()
subsets <- list(
  all      = d,
  isolates = d[d$source=="WGS",],
  MAGs     = d[d$source=="MAG",],
  iso_Gammaproteobacteria = d[d$source=="WGS" & d$cls=="Gammaproteobacteria",],
  iso_Bacilli             = d[d$source=="WGS" & d$cls=="Bacilli",],
  iso_Alphaproteobacteria = d[d$source=="WGS" & d$cls=="Alphaproteobacteria",],
  MAG_Gammaproteobacteria = d[d$source=="MAG" & d$cls=="Gammaproteobacteria",]
)
for(sn in names(subsets)) for(m in metrics){ r<-run_test(subsets[[sn]], m, sn); if(!is.null(r)) res[[paste(sn,m)]]<-r }
out <- do.call(rbind, res)
write.table(out, file.path(W,"stats_results.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

# group summary table
agg <- function(df, lab){
  g <- split(df, df$site)
  do.call(rbind, lapply(names(g), function(s){
    x<-g[[s]]
    data.frame(subset=lab, site=s, n=nrow(x),
      mean_defsys=round(mean(x$n_defense_systems),2), median_defsys=median(x$n_defense_systems),
      mean_types=round(mean(x$n_defense_types),2),
      mean_defpermbp=round(mean(x$def_per_mbp,na.rm=TRUE),3),
      pct_with_crispr=round(100*mean(x$n_crispr_arrays>0),1),
      mean_arrays=round(mean(x$n_crispr_arrays),2), mean_spacers=round(mean(x$n_spacers),2),
      pct_cas=round(100*mean(x$cas_present>0),1),
      mean_completeness=round(mean(x$completeness,na.rm=TRUE),1),
      mean_mbp=round(mean(x$genome_size_mbp,na.rm=TRUE),2))
  }))
}
sumtab <- rbind(agg(subsets$all,"all"), agg(subsets$isolates,"isolates"),
                agg(subsets$MAGs,"MAGs"), agg(subsets$iso_Gammaproteobacteria,"iso_Gamma"))
write.table(sumtab, file.path(W,"group_summary.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

# type composition by site (counts of system occurrences, all genomes and isolates-only)
tr <- read.delim(file.path(W,"type_records.tsv"), stringsAsFactors=FALSE)
comp_tab <- function(trsub, lab){
  if(nrow(trsub)==0) return(NULL)
  tab <- as.data.frame.matrix(table(trsub$system_type, trsub$site))
  for(s in c("S59","S60")) if(is.null(tab[[s]])) tab[[s]] <- 0
  tab$type <- rownames(tab)
  n59 <- sum(tab$S59); n60 <- sum(tab$S60)
  tab$pct59 <- round(100*tab$S59/n59,2); tab$pct60 <- round(100*tab$S60/n60,2)
  tab$subset <- lab
  tab[order(-(tab$S59+tab$S60)), c("subset","type","S59","S60","pct59","pct60")]
}
ct <- rbind(comp_tab(tr,"all"), comp_tab(tr[tr$source=="WGS",],"isolates"))
write.table(ct, file.path(W,"type_composition.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("STATS DONE\n"); print(out, row.names=FALSE)
cat("\n--- group summary ---\n"); print(sumtab, row.names=FALSE)
