#!/usr/bin/env Rscript
# Phylogeny-aware trait-environment test (Site 59 hypersaline vs Site 60 oasis).
# Source of Table 4 and Table S12. Derived from analyses-ibex/12_phylo_trait/scripts/phylo_stats2.R with:
#   * the working directory as first argument, the tree file as optional second argument;
#   * set.seed(SEED) before tree preparation and permutations (optional third argument, default 20261012);
#   * missing trait values allowed: each trait is tested on the genomes with a value (isolate MR59-10 has
#     no metabolic model, so its five model-derived traits are NA and those traits are tested on 210 genomes);
#   * Benjamini-Hochberg q values across the finite phyloglm tests.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) >= 1)
treefile <- if (length(args) >= 2) args[2] else "aquatic_bac120.tree"
seed <- if (length(args) >= 3) as.integer(args[3]) else 20261012L
suppressWarnings(suppressMessages({library(ape);library(caper);library(phylolm);library(phangorn)}))

W <- normalizePath(args[1])
set.seed(seed)   # before multi2di, which resolves polytomies at random, and before phylo.d permutations
tr  <- read.tree(file.path(W,treefile))
dat <- read.delim(file.path(W,"trait_table.tsv"), stringsAsFactors=FALSE)
rownames(dat) <- dat$catalog_key

common <- intersect(tr$tip.label, dat$catalog_key)
tr  <- keep.tip(tr, common)
# resolve polytomies, replace zero-length edges, midpoint-root (needed by phylo.d & phyloglm)
tr <- multi2di(tr)
tr$edge.length[tr$edge.length<=0] <- 1e-6
tr <- midpoint(tr)
tr$edge.length[tr$edge.length<=0] <- 1e-6
tr$node.label <- NULL   # drop FastTree support labels (caper rejects tip/node label clashes)
write.tree(tr, file.path(W,"aquatic_bac120.rooted.tree"))
dat <- dat[tr$tip.label, ]
dat$site  <- factor(dat$site, levels=c("S59","S60"))   # S59 = reference
dat$class <- factor(dat$class)
cat("tips:", length(tr$tip.label), " rooted:", is.rooted(tr), " binary:", is.binary(tr), "\n")

dat0 <- dat; tr0 <- tr
traits <- c("umuC_tls","ectoine","kdp_potassium","cysteate","taurine_dox","dsrAB",
            "sox_thiosulf","nif_nitrogenase","rubisco_cbb","hyd_nife","t4ss_conj","nir_denit")

res <- list()
for (tn in traits) {
  ok <- !is.na(dat0[[tn]])
  dat <- dat0[ok, ]; tr <- if (all(ok)) tr0 else drop.tip(tr0, dat0$catalog_key[!ok])
  dat <- dat[tr$tip.label, ]
  y <- dat[[tn]]
  p59 <- mean(y[dat$site=="S59"]); p60 <- mean(y[dat$site=="S60"])
  npos <- sum(y); nneg <- length(y)-npos
  cdat <- comparative.data(tr, data.frame(catalog_key=dat$catalog_key, dat[tn]), names.col="catalog_key", vcv=FALSE)
  row <- list(trait=tn, n_obs=length(y), n_S59=sum(dat$site=="S59"), n_S60=sum(dat$site=="S60"),
              S59_prev=sprintf("%.3f",p59), S60_prev=sprintf("%.3f",p60),
              n_pos=npos, n_neg=nneg, D=NA, D_p_random=NA, D_p_brownian=NA,
              glm_coef=NA, glm_p=NA, glm_class_site_p=NA,
              phyloglm_coef=NA, phyloglm_p=NA, phyloglm_alpha=NA, note="")
  if (npos<3 || nneg<3) { row$note<-"too few positives (low power)"; res[[tn]]<-row; next }

  # Fritz & Purvis D
  pd <- tryCatch(do.call(phylo.d, list(data=cdat, binvar=as.name(tn), permut=1000)),
                 error=function(e) NULL)
  if (!is.null(pd)) { row$D<-sprintf("%.3f",pd$DEstimate)
    row$D_p_random<-sprintf("%.3g",pd$Pval1); row$D_p_brownian<-sprintf("%.3g",pd$Pval0) }

  # ordinary logistic regression
  g <- tryCatch(glm(y ~ site, data=dat, family=binomial), error=function(e) NULL)
  if (!is.null(g)) { s<-summary(g)$coefficients
    if ("siteS60"%in%rownames(s)){row$glm_coef<-sprintf("%.3f",s["siteS60","Estimate"])
      row$glm_p<-sprintf("%.3g",s["siteS60","Pr(>|z|)"])} }
  gc <- tryCatch(glm(y ~ site + class, data=dat, family=binomial), error=function(e) NULL)
  if (!is.null(gc)){sc<-summary(gc)$coefficients
    if("siteS60"%in%rownames(sc)) row$glm_class_site_p<-sprintf("%.3g",sc["siteS60","Pr(>|z|)"])}

  # phylogenetic logistic regression (penalized MPLE, robust to separation)
  ph <- tryCatch({
    d2<-dat; d2$y<-y
    fit<-phyloglm(y~site,data=d2,phy=tr,method="logistic_MPLE",btol=50)
    sm<-summary(fit)$coefficients
    list(coef=sm["siteS60","Estimate"], p=sm["siteS60","p.value"], a=fit$alpha)
  }, error=function(e){row$note<<-paste(row$note,"phyloglm_err");NULL})
  if (!is.null(ph)){row$phyloglm_coef<-sprintf("%.3f",ph$coef)
    row$phyloglm_p<-sprintf("%.3g",ph$p); row$phyloglm_alpha<-sprintf("%.3g",ph$a)}
  res[[tn]] <- row
}

df <- do.call(rbind, lapply(res, function(r) as.data.frame(r, stringsAsFactors=FALSE)))
interp <- function(r){
  gp<-suppressWarnings(as.numeric(r["glm_p"])); pp<-suppressWarnings(as.numeric(r["phyloglm_p"]))
  if(is.na(gp)) return("low power")
  if(gp<0.05 && !is.na(pp) && pp<0.05) return("site-associated beyond phylogeny")
  if(gp<0.05 && (is.na(pp)||pp>=0.05)) return("tracks lineage turnover")
  "no site difference"
}
df$interpretation <- apply(df,1,interp)
pp <- suppressWarnings(as.numeric(df$phyloglm_p)); df$phyloglm_q <- NA
df$phyloglm_q[is.finite(pp)] <- sprintf("%.3g", p.adjust(pp[is.finite(pp)], "BH"))
write.table(df, file.path(W,"stats_results.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
print(df, row.names=FALSE)
