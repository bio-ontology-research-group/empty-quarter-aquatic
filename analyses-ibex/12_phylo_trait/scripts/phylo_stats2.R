#!/usr/bin/env Rscript
# Phylogeny-aware trait-environment test (Site 59 hypersaline vs Site 60 oasis).
.libPaths(c("~/Rlibs", .libPaths()))
suppressWarnings(suppressMessages({library(ape);library(caper);library(phylolm);library(phangorn)}))

W <- "/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/12_phylo_trait"
tr  <- read.tree(file.path(W,"aquatic_bac120.tree"))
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

traits <- c("umuC_tls","ectoine","kdp_potassium","cysteate","taurine_dox","dsrAB",
            "sox_thiosulf","nif_nitrogenase","rubisco_cbb","hyd_nife","t4ss_conj","nir_denit")

# one comparative.data holding all trait columns
cd  <- data.frame(catalog_key=dat$catalog_key, dat[traits])
cdat <- comparative.data(tr, cd, names.col="catalog_key", vcv=FALSE)

res <- list()
for (tn in traits) {
  y <- dat[[tn]]
  p59 <- mean(y[dat$site=="S59"]); p60 <- mean(y[dat$site=="S60"])
  npos <- sum(y); nneg <- length(y)-npos
  row <- list(trait=tn, S59_prev=sprintf("%.3f",p59), S60_prev=sprintf("%.3f",p60),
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
write.table(df, file.path(W,"stats_results.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
print(df, row.names=FALSE)
