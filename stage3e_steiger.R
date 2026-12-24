suppressPackageStartupMessages(library(TwoSampleMR))
args <- commandArgs(trailingOnly=TRUE)
d <- read.delim(args[1], stringsAsFactors=FALSE)
outf <- args[2]
keys <- unique(paste(d$symbol, d$role, d$pheno, sep="|"))
pop_prev_grid <- c(0.001, 0.01, 0.05, 0.10, 0.20, 0.30)
grid_source <- "assumed general-population prevalence sensitivity grid (0.001, 0.01, 0.05, 0.10, 0.20, 0.30); sample case fraction is NOT passed as prevalence"

res_list <- list()
sens_list <- list()

for (key in keys) {
  parts <- strsplit(key, "\\|")[[1]]
  sub <- d[paste(d$symbol, d$role, d$pheno, sep="|") == key, ]
  k <- nrow(sub)
  r_exp_vec <- abs(sub$beta_exp) * sqrt(2 * sub$MAF_exp * (1 - sub$MAF_exp))
  n_out_vec <- sub$num_cases + sub$num_controls
  n_exp <- sub$n_exp
  n_exp[!is.finite(n_exp) | is.na(n_exp)] <- mean(n_exp, na.rm=TRUE)
  af <- pmin(pmax(sub$eaf_out, 1e-6), 1 - 1e-6)

  # Non-case-fraction reference (sample case fraction, explicitly NOT used for primary direction/gating)
  r2_out_sf <- NA_real_
  p_sf <- NA_real_
  dir_sf <- NA
  if (!is.na(sub$num_controls[1]) && sub$num_controls[1] > 0) {
    prev_sf <- sub$num_cases[1] / n_out_vec[1]
    r_out_sf <- tryCatch(abs(get_r_from_lor(lor=sub$beta_out, af=af, ncase=sub$num_cases[1], ncontrol=sub$num_controls[1], prevalence=prev_sf)),
                         error=function(e) rep(NA_real_, k))
    r_out_sf[!is.finite(r_out_sf) | is.na(r_out_sf)] <- 0
    s_sf <- mr_steiger(p_exp=rep(1e-20, k), p_out=rep(1e-20, k), n_exp=n_exp, n_out=n_out_vec, r_exp=r_exp_vec, r_out=r_out_sf)
    r2_out_sf <- s_sf$r2_out
    p_sf <- s_sf$steiger_test
    dir_sf <- isTRUE(s_sf$correct_causal_direction)
  }

  p_grid <- numeric(length(pop_prev_grid))
  r2o_grid <- numeric(length(pop_prev_grid))
  dir_grid <- logical(length(pop_prev_grid))
  for (gi in seq_along(pop_prev_grid)) {
    pp <- pop_prev_grid[gi]
    r_out <- tryCatch(abs(get_r_from_lor(lor=sub$beta_out, af=af, ncase=sub$num_cases[1], ncontrol=sub$num_controls[1], prevalence=pp)),
                      error=function(e) rep(NA_real_, k))
    r_out[!is.finite(r_out) | is.na(r_out)] <- 0
    s <- mr_steiger(p_exp=rep(1e-20, k), p_out=rep(1e-20, k), n_exp=n_exp, n_out=n_out_vec, r_exp=r_exp_vec, r_out=r_out)
    p_grid[gi] <- s$steiger_test
    r2o_grid[gi] <- s$r2_out
    dir_grid[gi] <- isTRUE(s$correct_causal_direction)
    sens_list[[length(sens_list) + 1]] <- data.frame(symbol=parts[1], role=parts[2], pheno=parts[3], k=k,
                                                     prevalence_assumed=pp,
                                                     prevalence_source=grid_source,
                                                     r2_exp=s$r2_exp, r2_out=s$r2_out,
                                                     steiger_dir=isTRUE(s$correct_causal_direction),
                                                     steiger_p=s$steiger_test,
                                                     stringsAsFactors=FALSE)
  }
  imax <- which.max(p_grid)
  s_first <- mr_steiger(p_exp=rep(1e-20, k), p_out=rep(1e-20, k), n_exp=n_exp, n_out=n_out_vec, r_exp=r_exp_vec,
                       r_out=rep(sqrt(min(r2o_grid, na.rm=TRUE)), k))
  r2_exp_pair <- s_first$r2_exp
  if (length(r2_exp_pair) > 1) r2_exp_pair <- r2_exp_pair[1]
  dir_concord <- all(dir_grid)
  # Primary steiger_p = worst-case maximum P across the population prevalence grid;
  # correct_dir = TRUE only if direction is concordant across all grid points (and steiger_dir at worst P)
  dir_worst <- dir_grid[imax]
  correct_dir_primary <- dir_concord && dir_worst

  res_list[[length(res_list) + 1]] <- data.frame(
    symbol=parts[1], role=parts[2], pheno=parts[3], k=k,
    r2_exp=r2_exp_pair, r2_out=r2o_grid[imax],
    correct_dir=correct_dir_primary, steiger_p=p_grid[imax],
    steiger_dir_worst_p=dir_worst, steiger_dir_all_grid_concordant=dir_concord,
    prevalence_at_worst_p=pop_prev_grid[imax],
    r2_out_min_grid=min(r2o_grid), r2_out_max_grid=max(r2o_grid),
    steiger_p_min_grid=min(p_grid),
    steiger_p_sample_fraction=p_sf, r2_out_sample_fraction=r2_out_sf, steiger_dir_sample_fraction=dir_sf,
    sample_case_fraction=ifelse(!is.na(sub$num_controls[1]), sub$num_cases[1] / n_out_vec[1], NA_real_),
    n_exp_mean=mean(n_exp, na.rm=TRUE), n_out_total=n_out_vec[1],
    prevalence_source=grid_source, stringsAsFactors=FALSE)
}

out <- do.call(rbind, res_list)
write.table(out, outf, sep="\t", quote=FALSE, row.names=FALSE)
cat("Steiger primary (population-prevalence worst-case grid) rows:", nrow(out),
    " concordant correct_dir TRUE:", sum(out$correct_dir, na.rm=TRUE),
    " P<0.05:", sum(out$steiger_p < 0.05, na.rm=TRUE), "\n")

sens_file <- if (length(args) >= 3) args[3] else sub("\\.tsv$", "_pop_prev.tsv", outf)
sens_df <- do.call(rbind, sens_list)
write.table(sens_df, sens_file, sep="\t", quote=FALSE, row.names=FALSE)

mrg <- merge(sens_df, out[, c("symbol", "role", "pheno", "correct_dir", "steiger_p")],
             by=c("symbol", "role", "pheno"), suffixes=c("", "_primary"))
cat("Steiger grid vs primary summary: direction mismatches=",
    sum(mrg$steiger_dir != mrg$correct_dir),
    " P<0.05 status mismatches=",
    sum((mrg$steiger_p < 0.05) != (mrg$steiger_p_primary < 0.05)), "\n")
