#!/usr/bin/env Rscript
# Coverage-aware statistical diagnostic; original tables and models are untouched.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1L)
W <- normalizePath(args[1])
.libPaths(c("~/Rlibs", .libPaths()))
suppressPackageStartupMessages({library(ape); library(caper); library(phylolm); library(phangorn)})
set.seed(20261012)
dat <- read.delim(file.path(W, "trait_table.tsv"), na.strings="NA", stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(dat$catalog_key))
rownames(dat) <- dat$catalog_key
tr <- read.tree(file.path(W, "aquatic_bac120.tree"))
stopifnot(setequal(tr$tip.label, dat$catalog_key))
tr <- multi2di(tr)
tr$edge.length[tr$edge.length <= 0] <- 1e-6
tr <- midpoint(tr)
tr$edge.length[tr$edge.length <= 0] <- 1e-6
tr$node.label <- NULL
write.tree(tr, file.path(W, "diagnostic.rooted.tree"))
traits <- names(dat)[6:ncol(dat)]
warnings <- list()
results <- lapply(traits, function(tn) {
  d <- dat[is.finite(dat[[tn]]), , drop=FALSE]
  tree <- keep.tip(tr, rownames(d))
  d <- d[tree$tip.label, , drop=FALSE]
  d$y <- d[[tn]]
  d$site <- factor(d$site, levels=c("S59", "S60"))
  d$class <- factor(d$class)
  r <- data.frame(trait=tn, n=nrow(d), n_positive=sum(d$y),
                  n_missing=nrow(dat)-nrow(d), coef=NA_real_, p=NA_real_,
                  alpha=NA_real_, convergence=NA_character_, class_p=NA_real_,
                  status="not_fit", warning="", stringsAsFactors=FALSE)
  if (sum(d$y) < 3 || sum(1-d$y) < 3) {r$status <- "too_few_outcomes"; return(r)}
  ws <- character()
  fit <- tryCatch(withCallingHandlers(
    phyloglm(y~site, data=d, phy=tree, method="logistic_MPLE", btol=50),
    warning=function(w) {ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")}),
    error=function(e) {r$status <<- paste("error", conditionMessage(e)); NULL})
  if (!is.null(fit)) {
    sm <- summary(fit)$coefficients
    r$coef <- sm["siteS60", "Estimate"]; r$p <- sm["siteS60", "p.value"]
    r$alpha <- fit$alpha
    r$convergence <- if (is.null(fit$convergence)) "not_exposed" else paste(fit$convergence, collapse=",")
    r$status <- "fit_returned"
    saveRDS(fit, file.path(W, paste0("fit_",tn,".rds")))
  }
  r$warning <- paste(unique(ws), collapse=" | ")
  gc <- tryCatch(withCallingHandlers(glm(y~site+class, data=d, family=binomial),
    warning=function(w) invokeRestart("muffleWarning")), error=function(e) NULL)
  if (!is.null(gc)) {
    co <- summary(gc)$coefficients
    if ("siteS60" %in% rownames(co)) r$class_p <- co["siteS60", "Pr(>|z|)"]
  }
  r
})
out <- do.call(rbind, results)
ok <- is.finite(out$p)
out$q_finite <- NA_real_; out$q_planned <- NA_real_
out$q_finite[ok] <- p.adjust(out$p[ok], "BH")
out$q_planned[ok] <- p.adjust(out$p[ok], "BH", n=length(traits))
write.table(out, file.path(W,"diagnostic-tests.tsv"), sep="\t", row.names=FALSE, quote=TRUE)
capture.output(sessionInfo(), file=file.path(W,"R-session.txt"))
print(out)
