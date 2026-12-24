# SuSiE-coloc for candidate pairs using 1000G EUR LD (Amendment 1 §A1.1).
# Usage: Rscript susie_coloc.R <pairs.tsv> <susie_dir> <out.tsv>
#   pairs.tsv : oid symbol pheno
#   susie_dir : <oid>__<pheno>.meta.tsv (rsid, z_exp, z_out, n1, n2) + .R.bin (float32 row-major n x n)
# Output columns: pair, oid, symbol, pheno, nsnps, n_cs1, n_cs2, susie_h4_max, susie_h4_min_hit, abf_h4, note
suppressPackageStartupMessages({ library(susieR); library(coloc) })

args <- commandArgs(trailingOnly=TRUE)
pairs <- read.delim(args[1], stringsAsFactors=FALSE)
sdir <- args[2]
outf <- args[3]
out <- file(outf, "wt")
writeLines("pair\toid\tsymbol\tpheno\tnsnps\tn_cs1\tn_cs2\tsusie_h4_max\tbest_hit1\tbest_hit2\tabf_h4\tpp_h3\tconv\tnote", out)

run_one <- function(oid, symbol, pheno) {
  meta_f <- file.path(sdir, sprintf("%s__%s.meta.tsv", oid, pheno))
  r_f <- file.path(sdir, sprintf("%s__%s.R.bin", oid, pheno))
  if (!file.exists(meta_f) || !file.exists(r_f)) return(list(note="missing_input"))
  m <- read.delim(meta_f)
  n <- nrow(m)
  con <- file(r_f, "rb"); v <- readBin(con, what="numeric", n=n*n, size=4); close(con)
  if (length(v) != n*n) return(list(note="ld_size_mismatch"))
  R <- matrix(v, nrow=n, ncol=n, byrow=TRUE)
  R <- (R + t(R))/2; diag(R) <- 1
  # eigen-decomposition; project to PSD if needed
  ee <- eigen(R, symmetric=TRUE)
  if (min(ee$values) < 1e-4) {
    R <- ee$vectors %*% diag(pmax(ee$values, 1e-4)) %*% t(ee$vectors)
    R <- (R + t(R))/2; d <- sqrt(diag(R)); R <- R / outer(d, d); diag(R) <- 1
  }
  rownames(R) <- m$rsid; colnames(R) <- m$rsid
  names(m$z_exp) <- m$rsid; names(m$z_out) <- m$rsid
  s1 <- tryCatch(susie_rss(z=m$z_exp, R=R, n=median(m$n1), L=10, max_iter=300, verbose=FALSE),
                 error=function(e) e)
  if (inherits(s1, "error")) return(list(note=paste0("susie1_err:", conditionMessage(s1))))
  s2 <- tryCatch(susie_rss(z=m$z_out, R=R, n=median(m$n2), L=10, max_iter=300, verbose=FALSE),
                 error=function(e) e)
  if (inherits(s2, "error")) return(list(note=paste0("susie2_err:", conditionMessage(s2))))
  cc <- tryCatch(coloc.susie(s1, s2), error=function(e) e)
  if (inherits(cc, "error")) return(list(note=paste0("coloc_err:", conditionMessage(cc))))
  sm <- cc$summary
  if (is.null(sm) || nrow(sm) == 0) return(list(note="no_summary"))
  j <- which.max(sm$PP.H4.abf)
  list(nsnps=n, n_cs1=length(s1$sets$cs), n_cs2=length(s2$sets$cs), conv1=s1$converged, conv2=s2$converged,
       h4max=sm$PP.H4.abf[j], hit1=sm$hit1[j], hit2=sm$hit2[j], pp3=sm$PP.H3.abf[j], conv=paste0(as.integer(s1$converged), as.integer(s2$converged)), note="ok", abf=NA)
}

for (i in seq_len(nrow(pairs))) {
  oid <- pairs$oid[i]; symbol <- pairs$symbol[i]; pheno <- pairs$pheno[i]
  r <- tryCatch(run_one(oid, symbol, pheno), error=function(e) list(note=paste0("ERR:", conditionMessage(e))))
  pair <- paste0(oid, "__", pheno)
  writeLines(paste(pair, oid, symbol, pheno,
                   ifelse(is.null(r$nsnps), NA, r$nsnps),
                   ifelse(is.null(r$n_cs1), NA, r$n_cs1),
                   ifelse(is.null(r$n_cs2), NA, r$n_cs2),
                   ifelse(is.null(r$h4max), NA, sprintf("%.4f", r$h4max)),
                   ifelse(is.null(r$hit1), NA, r$hit1),
                   ifelse(is.null(r$hit2), NA, r$hit2),
                   ifelse(is.null(r$abf), NA, r$abf),
                   ifelse(is.null(r$pp3), NA, sprintf("%.4f", r$pp3)),
                   ifelse(is.null(r$conv), NA, r$conv),
                   ifelse(is.null(r$note), "", r$note), sep="\t"), out)
  flush(out)
  cat(sprintf("%d/%d %s %s note=%s h4=%s\n", i, nrow(pairs), oid, pheno,
              ifelse(is.null(r$note), "", r$note), ifelse(is.null(r$h4max), "NA", sprintf("%.3f", r$h4max))))
}
close(out)
cat("DONE\n")