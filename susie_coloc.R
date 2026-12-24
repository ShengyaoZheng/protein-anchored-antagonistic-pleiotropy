suppressPackageStartupMessages({ library(susieR); library(coloc) })
args <- commandArgs(trailingOnly=TRUE)
pairs <- read.delim(args[1], stringsAsFactors=FALSE)
sdir <- args[2]
outf <- args[3]
odir <- dirname(outf)
out <- file(outf, "wt")
out_ervt <- file(file.path(odir, "stage3b_susie_coloc_ervTRUE.tsv"), "wt")
out_cmp <- file(file.path(odir, "stage3b_susie_erv_comparison_metrics.tsv"), "wt")

hdr13 <- "pair\toid\tsymbol\tpheno\tnsnps\tn_cs1\tn_cs2\tsusie_h4_max\tbest_hit1\tbest_hit2\tpp_h3\tconv\tnote"
writeLines(hdr13, out)
writeLines(hdr13, out_ervt)
writeLines("pair\tsymbol\tpheno\tn_cs1_ervFALSE\tn_cs2_ervFALSE\th4_ervFALSE\tconv_ervFALSE\ts1_sigma2_ervFALSE\ts2_sigma2_ervFALSE\tn_cs1_ervTRUE\tn_cs2_ervTRUE\th4_ervTRUE\tconv_ervTRUE\ts1_sigma2_ervTRUE\ts2_sigma2_ervTRUE\tnote_ervTRUE", out_cmp)

fit_erv_mode <- function(m, R, erv) {
  n <- nrow(m)
  s1 <- tryCatch(suppressMessages(susie_rss(z=m$z_exp, R=R, n=median(m$n1), L=10, max_iter=300,
                                           estimate_residual_variance=erv, verbose=FALSE)),
                 error=function(e) e)
  if (inherits(s1, "error")) return(list(note=paste0("susie1_err:", conditionMessage(s1)), nsnps=n))
  s2 <- tryCatch(suppressMessages(susie_rss(z=m$z_out, R=R, n=median(m$n2), L=10, max_iter=300,
                                           estimate_residual_variance=erv, verbose=FALSE)),
                 error=function(e) e)
  if (inherits(s2, "error")) return(list(note=paste0("susie2_err:", conditionMessage(s2)), nsnps=n))
  ncs1 <- length(s1$sets$cs); ncs2 <- length(s2$sets$cs)
  conv <- paste0(as.integer(s1$converged), as.integer(s2$converged))
  s1s2 <- s1$sigma2; s2s2 <- s2$sigma2
  cc <- tryCatch(coloc.susie(s1, s2), error=function(e) e)
  if (inherits(cc, "error")) return(list(note=paste0("coloc_err:", conditionMessage(cc)), nsnps=n,
                                         n_cs1=ncs1, n_cs2=ncs2, conv=conv, s1_sigma2=s1s2, s2_sigma2=s2s2))
  sm <- cc$summary
  if (is.null(sm) || nrow(sm) == 0) {
    msg <- if (ncs1 == 0 || ncs2 == 0) paste0("no_credible_set(ncs1=", ncs1, ",ncs2=", ncs2, ")") else "no_paired_credset"
    return(list(note=msg, nsnps=n, n_cs1=ncs1, n_cs2=ncs2, conv=conv, s1_sigma2=s1s2, s2_sigma2=s2s2))
  }
  j <- which.max(sm$PP.H4.abf)
  list(nsnps=n, n_cs1=ncs1, n_cs2=ncs2, conv1=s1$converged, conv2=s2$converged,
       h4max=sm$PP.H4.abf[j], hit1=sm$hit1[j], hit2=sm$hit2[j], pp3=sm$PP.H3.abf[j], conv=conv, note="ok",
       s1_sigma2=s1s2, s2_sigma2=s2s2)
}

run_one <- function(oid, symbol, pheno) {
  meta_f <- file.path(sdir, sprintf("%s__%s.meta.tsv", oid, pheno))
  r_f <- file.path(sdir, sprintf("%s__%s.R.bin", oid, pheno))
  if (!file.exists(meta_f) || !file.exists(r_f)) return(list(f=list(note="missing_input"), t=list(note="missing_input")))
  m <- read.delim(meta_f)
  n <- nrow(m)
  con <- file(r_f, "rb"); v <- readBin(con, what="numeric", n=n*n, size=4); close(con)
  if (length(v) != n*n) return(list(f=list(note="ld_size_mismatch", nsnps=n), t=list(note="ld_size_mismatch", nsnps=n)))
  R <- matrix(v, nrow=n, ncol=n, byrow=TRUE)
  R <- (R + t(R))/2; diag(R) <- 1
  ee <- eigen(R, symmetric=TRUE)
  if (min(ee$values) < 1e-4) {
    R <- ee$vectors %*% diag(pmax(ee$values, 1e-4)) %*% t(ee$vectors)
    R <- (R + t(R))/2; d <- sqrt(diag(R)); R <- R / outer(d, d); diag(R) <- 1
  }
  rownames(R) <- m$rsid; colnames(R) <- m$rsid
  names(m$z_exp) <- m$rsid; names(m$z_out) <- m$rsid
  list(f=fit_erv_mode(m, R, FALSE), t=fit_erv_mode(m, R, TRUE))
}

fmt13 <- function(pair, oid, symbol, pheno, r) {
  paste(pair, oid, symbol, pheno,
        ifelse(is.null(r$nsnps), NA, r$nsnps),
        ifelse(is.null(r$n_cs1), NA, r$n_cs1),
        ifelse(is.null(r$n_cs2), NA, r$n_cs2),
        ifelse(is.null(r$h4max), NA, r$h4max),
        ifelse(is.null(r$hit1), NA, r$hit1),
        ifelse(is.null(r$hit2), NA, r$hit2),
        ifelse(is.null(r$pp3), NA, r$pp3),
        ifelse(is.null(r$conv), NA, r$conv),
        r$note, sep = "\t")
}

fmtv <- function(x) ifelse(is.null(x) || length(x) == 0 || (length(x) == 1 && is.na(x)), NA, x)

for (i in seq_len(nrow(pairs))) {
  oid <- pairs$oid[i]; symbol <- pairs$symbol[i]; pheno <- pairs$pheno[i]
  pr <- tryCatch(run_one(oid, symbol, pheno),
                 error=function(e) list(f=list(note=paste0("ERR:", conditionMessage(e))),
                                        t=list(note=paste0("ERR:", conditionMessage(e)))))
  pair <- paste0(oid, "__", pheno)
  rf <- pr$f; rt <- pr$t
  writeLines(fmt13(pair, oid, symbol, pheno, rf), con = out)
  writeLines(fmt13(pair, oid, symbol, pheno, rt), con = out_ervt)
  writeLines(paste(pair, symbol, pheno,
                   fmtv(rf$n_cs1), fmtv(rf$n_cs2), fmtv(rf$h4max), fmtv(rf$conv), fmtv(rf$s1_sigma2), fmtv(rf$s2_sigma2),
                   fmtv(rt$n_cs1), fmtv(rt$n_cs2), fmtv(rt$h4max), fmtv(rt$conv), fmtv(rt$s1_sigma2), fmtv(rt$s2_sigma2),
                   rt$note, sep = "\t"), con = out_cmp)
  cat(sprintf("SuSiE pair %d/%d %s: ncs2(F)=%s ncs2(T)=%s\n", i, nrow(pairs), pair,
              ifelse(is.null(rf$n_cs2), "NA", rf$n_cs2), ifelse(is.null(rt$n_cs2), "NA", rt$n_cs2)), sep="")
}
close(out)
close(out_ervt)
close(out_cmp)
