suppressPackageStartupMessages(library(coloc))
args <- commandArgs(trailingOnly=TRUE)
here <- dirname(sub("--file=", "", commandArgs(trailingOnly=FALSE)[grep("--file=", commandArgs(trailingOnly=FALSE))][1]))
source(file.path(here, "lib/coloc_utils.R"))
pairs_file <- args[1]
indir <- args[2]
outfile <- args[3]
pr <- readLines(pairs_file)
pr <- pr[nzchar(pr)]
out <- data.frame(pair=character(), p12=numeric(), nsnps=integer(), H0=numeric(), H1=numeric(),
                  H2=numeric(), H3=numeric(), H4=numeric(), top_rsid=character(), top_pp=numeric(),
                  stringsAsFactors=FALSE)
for (p in pr) {
  f <- file.path(indir, paste0(p, ".tsv.gz"))
  if (!file.exists(f)) f <- file.path(indir, paste0(p, ".tsv"))
  if (!file.exists(f)) { cat("missing", f, "\n"); next }
  d <- read.delim(f)
  if (nrow(d) < 100) next
  bs <- build_coloc_datasets(d, snp_mode="pos")
  for (p12 in c(1e-6, 1e-5, 1e-4)) {
    r <- tryCatch(coloc.abf(bs$d1, bs$d2, p1=1e-4, p2=1e-4, p12=p12), error=function(e) NULL)
    if (is.null(r)) next
    s <- r$summary
    res <- r$results
    j <- which.max(res$SNP.PP.H4)
    tp <- res$snp[j]
    rid <- d$rsid[match(tp, as.character(d$pos))]
    out[nrow(out)+1, ] <- list(p, p12, as.integer(s["nsnps"]), s["PP.H0.abf"], s["PP.H1.abf"],
                               s["PP.H2.abf"], s["PP.H3.abf"], s["PP.H4.abf"],
                               ifelse(is.na(rid), "", rid), res$SNP.PP.H4[j])
  }
}
write.table(out, outfile, sep="\t", quote=FALSE, row.names=FALSE)
cat("done", nrow(out), "\n")
