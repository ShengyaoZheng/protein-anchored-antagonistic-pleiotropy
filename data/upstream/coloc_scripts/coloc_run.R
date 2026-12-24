# coloc.abf per pair (SAP v1.0 Step 2), default priors p1=1e-4, p2=1e-4, p12=1e-5
# input : coloc/input/<oid>__<pheno>.tsv  (pos snp rsid ea oa beta se maf n1 bo seo af_alt n2 s2)
# output: coloc/coloc_results.tsv
#   exposure d1: quant, sdY=1 (UKB-PPP inverse-normalised cis-pQTL), N=n1, MAF=maf
#   outcome  d2: cc, N=n2, s=s2 (cases/(cases+controls)), MAF=af_alt
suppressPackageStartupMessages(library(coloc))
args <- commandArgs(trailingOnly=TRUE)
indir <- args[1]
outfile <- args[2]
fs <- sort(list.files(indir, pattern="\\.tsv$", full.names=TRUE))
cat("files:", length(fs), "\n")
t0 <- Sys.time()
logc <- file(outfile, "wt")
writeLines("pair\tnsnps\tH0\tH1\tH2\tH3\tH4\ttop_pos\ttop_rsid\ttop_pp", logc)
n_err <- 0
for (i in seq_along(fs)) {
  f <- fs[i]
  pair <- sub("\\.tsv$", "", basename(f))
  d <- tryCatch(read.delim(f), error=function(e) NULL)
  n <- if (is.null(d)) 0 else nrow(d)
  if (n < 100) {
    writeLines(paste0(pair, "\t", n, "\t", paste(rep("NA", 8), collapse="\t")), logc); next
  }
  d1 <- list(beta=d$beta, varbeta=d$se^2, snp=as.character(d$pos), position=d$pos,
             N=d$n1, MAF=d$maf, type="quant", sdY=1)
  # finngen quant endpoints (BMI_IRN, HEIGHT_IRN, WEIGHT_IRN): num_controls=0 -> s2=1
  # -> outcome must be type="quant" (inverse-rank normalised, N=num_cases, sdY=1)
  if (d$s2[1] >= 1 - 1e-9) {
    d2 <- list(beta=d$bo, varbeta=d$seo^2, snp=as.character(d$pos), position=d$pos,
               N=d$n2[1], MAF=d$af_alt, type="quant", sdY=1)
  } else {
    d2 <- list(beta=d$bo, varbeta=d$seo^2, snp=as.character(d$pos), position=d$pos,
               N=d$n2, MAF=d$af_alt, s=d$s2[1], type="cc")
  }
  r <- tryCatch(coloc.abf(d1, d2), error=function(e) NULL)
  if (is.null(r)) {
    n_err <- n_err + 1
    writeLines(paste0(pair, "\t", n, "\t", paste(rep("NA", 8), collapse="\t")), logc); next
  }
  s <- r$summary
  res <- r$results
  j <- which.max(res$SNP.PP.H4)
  top_pos <- res$snp[j]
  top_rsid <- d$rsid[match(top_pos, as.character(d$pos))]
  if (is.na(top_rsid)) top_rsid <- ""
  writeLines(paste(pair, s["nsnps"], s["PP.H0.abf"], s["PP.H1.abf"], s["PP.H2.abf"], s["PP.H3.abf"], s["PP.H4.abf"],
                   top_pos, top_rsid, res$SNP.PP.H4[j], sep="\t"), logc)
  if (i %% 200 == 0) {
    flush(logc)
    cat(sprintf("%d/%d elapsed=%.0fs errors=%d\n", i, length(fs),
                as.numeric(difftime(Sys.time(), t0, units="secs")), n_err))
  }
}
close(logc)
cat("coloc loop done elapsed=", as.numeric(difftime(Sys.time(), t0, units="secs")), "s errors=", n_err, "\n")