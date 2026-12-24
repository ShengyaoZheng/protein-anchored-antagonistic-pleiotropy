suppressMessages(library(TwoSampleMR))
suppressMessages(library(coloc))
code_dir <- Sys.getenv("HG_CODE_DIR", getwd())
source(file.path(code_dir, "lib", "coloc_utils.R"))
root <- Sys.getenv("HG_ANALYSIS_ROOT")
outdir <- if (nzchar(Sys.getenv("HG_OUT_DIR"))) Sys.getenv("HG_OUT_DIR") else file.path(root, "out")
datadir <- if (nzchar(Sys.getenv("HG_DATA_DIR"))) Sys.getenv("HG_DATA_DIR") else file.path(dirname(code_dir), "data")

d <- read.delim(file.path(outdir, "stage6_egger_input.tsv"), stringsAsFactors=FALSE)
out <- list(); k <- 0
for (id in unique(paste(d$symbol, d$role))) {
  z <- d[paste(d$symbol, d$role) == id, ]
  k <- k + 1
  if (nrow(z) >= 3) {
    ed <- tryCatch(TwoSampleMR:::mr_egger_regression(b_exp=z$beta_exp, b_out=z$beta_out, se_exp=z$se_exp, se_out=z$se_out, parameters=list()), error=function(e) NULL)
    if (!is.null(ed)) {
      out[[k]] <- data.frame(symbol=z$symbol[1], role=z$role[1], pheno=z$pheno[1], nsnp=nrow(z),
                             egger_slope=ed$b, egger_slope_se=ed$se, egger_slope_p=ed$pval,
                             egger_intercept=ed$b_i, egger_int_se=ed$se_i, egger_int_p=ed$pval_i, egger_Qp=ed$Q_pval)
      next
    }
  }
  out[[k]] <- data.frame(symbol=z$symbol[1], role=z$role[1], pheno=z$pheno[1], nsnp=nrow(z),
                         egger_slope=NA, egger_slope_se=NA, egger_slope_p=NA,
                         egger_intercept=NA, egger_int_se=NA, egger_int_p=NA, egger_Qp=NA)
}
write.table(do.call(rbind, out), file.path(outdir, "stage6_mr_egger.tsv"), sep="\t", row.names=FALSE, quote=FALSE)

pair <- read.delim(file.path(outdir, "stage1_coloc_pair_table.tsv"), stringsAsFactors=FALSE)
s3 <- read.delim(file.path(outdir, "stage3_summary.tsv"), stringsAsFactors=FALSE)
cres <- list(); j <- 0
for (i in seq_len(nrow(s3))) {
  sym <- s3$symbol[i]; role <- s3$role[i]; ep <- s3$pheno[i]
  oid <- pair$oid[pair$symbol == sym][1]
  fn <- file.path(datadir, "coloc_input_24", paste0(oid, "__", ep, ".tsv.gz"))
  if (!file.exists(fn)) fn <- sub("\\.tsv\\.gz$", ".tsv", fn)
  if (!file.exists(fn)) next
  df <- read.delim(fn)
  bs <- build_coloc_datasets(df, snp_mode="pos")
  cc <- coloc.abf(bs$d1, bs$d2, p1=1e-4, p2=1e-4, p12=1e-5)
  r3 <- coloc.abf(bs$d1, bs$d2, p1=1e-4, p2=1e-4, p12=1e-3)
  r6 <- coloc.abf(bs$d1, bs$d2, p1=1e-4, p2=1e-4, p12=1e-6)
  r4 <- coloc.abf(bs$d1, bs$d2, p1=1e-4, p2=1e-4, p12=1e-4)
  pp <- cc$summary
  abf_ref <- s3$abf_h4[i]
  j <- j + 1
  cres[[j]] <- data.frame(symbol=sym, role=role, pheno=ep, nsnps_coloc=as.numeric(pp["nsnps"]),
                          H4_default=as.numeric(pp["PP.H4.abf"]), H3_default=as.numeric(pp["PP.H3.abf"]),
                          H4_over_H3=as.numeric(pp["PP.H4.abf"]) / max(as.numeric(pp["PP.H3.abf"]), 1e-12),
                          H4_at_p12_1e6=as.numeric(r6$summary["PP.H4.abf"]),
                          H4_at_p12_1e4=as.numeric(r4$summary["PP.H4.abf"]),
                          H4_at_p12_1e3=as.numeric(r3$summary["PP.H4.abf"]),
                          abf_ref_diff=as.numeric(pp["PP.H4.abf"]) - abf_ref)
}
cout <- do.call(rbind, cres)
write.table(cout, file.path(outdir, "stage6_coloc_h4h3.tsv"), sep="\t", row.names=FALSE, quote=FALSE)
cat("coloc abf diff max:", max(abs(cout$abf_ref_diff), na.rm=TRUE), "\n")
