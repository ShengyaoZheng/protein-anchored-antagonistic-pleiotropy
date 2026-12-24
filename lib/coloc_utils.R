build_coloc_datasets <- function(d, snp_mode = "pos") {
  d <- d[!is.na(d$beta) & !is.na(d$se) & !is.na(d$bo) & !is.na(d$seo), ]
  d <- d[d$se > 0 & d$seo > 0, ]
  if (snp_mode == "pos") {
    d <- d[!duplicated(d$pos), ]
    snp_id <- as.character(d$pos)
  } else {
    d <- d[!duplicated(d$rsid), ]
    snp_id <- as.character(d$rsid)
  }
  pos <- as.numeric(d$pos)
  d1 <- list(beta = as.numeric(d$beta), varbeta = as.numeric(d$se)^2, snp = snp_id,
             position = pos, N = as.numeric(d$n1), MAF = as.numeric(d$maf),
             type = "quant", sdY = 1)
  if (as.numeric(d$s2[1]) >= 1 - 1e-9) {
    d2 <- list(beta = as.numeric(d$bo), varbeta = as.numeric(d$seo)^2, snp = snp_id,
               position = pos, N = as.numeric(d$n2[1]), MAF = as.numeric(d$af_alt),
               type = "quant", sdY = 1)
  } else {
    d2 <- list(beta = as.numeric(d$bo), varbeta = as.numeric(d$seo)^2, snp = snp_id,
               position = pos, N = as.numeric(d$n2), MAF = as.numeric(d$af_alt),
               s = as.numeric(d$s2[1]), type = "cc")
  }
  list(d1 = d1, d2 = d2)
}
