suppressPackageStartupMessages({ library(MendelianRandomization) })
args <- commandArgs(trailingOnly=TRUE)
d <- read.delim(args[1], stringsAsFactors=FALSE)
outf <- args[2]
confs <- c("BMI_IRN", "HEIGHT_IRN", "CURRENT_SMOKER")
syms <- unique(d$symbol)
out <- data.frame()
for (sym in syms) {
  roles <- unique(d$role[d$symbol == sym])
  for (rl in roles) {
    ph <- unique(d$pheno[d$symbol == sym & d$role == rl])
    for (cf in confs) {
      g <- d[d$symbol == sym & d$role == rl & d$pheno == ph & d$conf == cf, ]
      k <- nrow(g)
      kcis <- sum(g$src %in% c("cis", "both"))
      if (k >= 3 && kcis >= 1) {
        X <- as.matrix(cbind(g$beta_exp, g$beta_conf))
        sx <- as.matrix(cbind(g$se_exp, g$se_conf))
        rk <- qr(X)$rank
        if (rk == 2) {
          obj <- mr_mvinput(bx=X, bxse=sx, by=g$beta_out, byse=g$se_out)
          fit <- tryCatch(mr_mvivw(obj, model="random", distribution="normal"), error=function(e) e)
          if (!inherits(fit, "error")) {
            est <- as.numeric(fit@Estimate)
            se <- as.numeric(fit@StdError)
            pv <- as.numeric(fit@Pvalue)
            lo <- as.numeric(fit@CILower)
            hi <- as.numeric(fit@CIUpper)
                        het <- as.numeric(fit@Heter.Stat)
            row <- data.frame(symbol=sym, role=rl, pheno=ph, conf=cf, k=k, k_cis=kcis,
                              beta_protein=est[1], se_protein=se[1], p_protein=pv[1],
                              ci_low_protein=lo[1], ci_high_protein=hi[1],
                              beta_conf=est[2], se_conf=se[2], p_conf=pv[2],
                              heter_q=ifelse(length(het)>=1, het[1], NA),
                              heter_p=ifelse(length(het)>=2, het[2], NA),
                              note="ok", stringsAsFactors=FALSE)
          } else {
            row <- data.frame(symbol=sym, role=rl, pheno=ph, conf=cf, k=k, k_cis=kcis,
                              beta_protein=NA, se_protein=NA, p_protein=NA, ci_low_protein=NA, ci_high_protein=NA,
                              beta_conf=NA, se_conf=NA, p_conf=NA, heter_q=NA, heter_p=NA,
                              note=paste0("fit_error:", substr(conditionMessage(fit), 1, 80)), stringsAsFactors=FALSE)
          }
        } else {
          row <- data.frame(symbol=sym, role=rl, pheno=ph, conf=cf, k=k, k_cis=kcis,
                            beta_protein=NA, se_protein=NA, p_protein=NA, ci_low_protein=NA, ci_high_protein=NA,
                            beta_conf=NA, se_conf=NA, p_conf=NA, heter_q=NA, heter_p=NA,
                            note="rank_deficient", stringsAsFactors=FALSE)
        }
      } else {
        row <- data.frame(symbol=sym, role=rl, pheno=ph, conf=cf, k=k, k_cis=kcis,
                          beta_protein=NA, se_protein=NA, p_protein=NA, ci_low_protein=NA, ci_high_protein=NA,
                          beta_conf=NA, se_conf=NA, p_conf=NA, heter_q=NA, heter_p=NA,
                          note=paste0("too_few_instruments(k=", k, ",k_cis=", kcis, ")"), stringsAsFactors=FALSE)
      }
      out <- rbind(out, row)
    }
  }
}
write.table(out, outf, sep="\t", quote=FALSE, row.names=FALSE)
cat("MVMR models:", nrow(out), "ok:", sum(out$note == "ok"), "\n")
