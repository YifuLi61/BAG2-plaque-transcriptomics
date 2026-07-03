required_packages <- c("data.table", "dplyr", "ggplot2", "TwoSampleMR")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(TwoSampleMR)
})

data_dir <- file.path("data", "mr")
result_dir <- file.path("results", "figure3A_S6_MR")
figure_dir <- file.path("figures", "figure3A_S6_MR")

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

eqtl_file <- file.path(data_dir, "BAG2_ArteryTibial_fromBESD_query1.txt")
if (!file.exists(eqtl_file)) {
  eqtl_file <- file.path(
    "..", "MR", "MR_BAG2_Artery_Tibial_to_CAD",
    "BAG2_ArteryTibial_fromBESD_query1.txt"
  )
}
if (!file.exists(eqtl_file)) {
  stop("Missing BAG2 tibial eQTL query file. Put BAG2_ArteryTibial_fromBESD_query1.txt under data/mr/.")
}

outcomes <- data.table(
  outcome_label = c("SPA", "Firth"),
  id = c("ebi-a-GCST90013868", "ebi-a-GCST90013864"),
  outcome_name = c("CAD (SPA)", "CAD (Firth)")
)

# Locked BAG2 tibial-artery eQTL instruments selected from the upstream
# coloc/coloc.susie-supported locus analysis summarized by script 10.
iv_snps <- c("rs223282", "rs223293", "rs79471637")
n_exp <- 489
n_out <- 352063

save_pdf <- function(plot, path, width = 7, height = 5) {
  ggsave(path, plot, width = width, height = height, device = cairo_pdf)
  preview_dir <- file.path("results", "preview")
  dir.create(preview_dir, recursive = TRUE, showWarnings = FALSE)
  preview_path <- file.path(
    preview_dir,
    paste0(tools::file_path_sans_ext(basename(path)), ".png")
  )
  ggsave(preview_path, plot, width = width, height = height, dpi = 180)
}

read_exposure <- function(path, snps) {
  eqtl <- fread(path)
  se_col <- if ("se" %in% names(eqtl)) {
    "se"
  } else if ("SE" %in% names(eqtl)) {
    "SE"
  } else {
    stop("No se/SE column in eQTL file.")
  }

  needed <- c("SNP", "A1", "A2", "b", se_col, "p")
  missing <- setdiff(needed, names(eqtl))
  if (length(missing) > 0) {
    stop("Missing required eQTL columns: ", paste(missing, collapse = ", "))
  }

  exposure <- eqtl[SNP %in% snps, .(
    SNP,
    beta.exposure = as.numeric(b),
    se.exposure = as.numeric(get(se_col)),
    pval.exposure = as.numeric(p),
    effect_allele.exposure = A1,
    other_allele.exposure = A2
  )]

  if (nrow(exposure) != length(snps)) {
    stop("Not all predefined IV SNPs were found in the eQTL file.")
  }

  exposure <- exposure[match(snps, SNP)]
  exp_fmt <- format_data(
    as.data.frame(exposure),
    type = "exposure",
    snp_col = "SNP",
    beta_col = "beta.exposure",
    se_col = "se.exposure",
    effect_allele_col = "effect_allele.exposure",
    other_allele_col = "other_allele.exposure",
    pval_col = "pval.exposure"
  )
  exp_fmt$exposure <- "BAG2 expression (Artery Tibial eQTL)"
  exp_fmt$id.exposure <- "BAG2_TIBIAL"
  exp_fmt
}

read_locked_mr_table <- function(file_names, outcome_label, label) {
  candidates <- unlist(lapply(file_names, function(name) {
    c(
      file.path(data_dir, name),
      file.path(data_dir, "sensitivity", name),
      file.path(
        "..", "MR", "MR_TIBIAL_singleSNP_sharedHits_to_CAD",
        name
      )
    )
  }))
  candidates <- candidates[file.exists(candidates)]
  if (length(candidates) == 0) {
    return(NULL)
  }

  message("Using locked ", label, " results for ", outcome_label, ": ", basename(candidates[1]))
  as.data.frame(fread(candidates[1]))
}

run_one_outcome <- function(exp_fmt, outcome_id, outcome_label, outcome_name) {
  cached_harmonised <- c(
    file.path(data_dir, paste0("harmonised_", outcome_label, ".tsv")),
    file.path(data_dir, "harmonised", paste0("harmonised_", outcome_label, ".tsv")),
    file.path(data_dir, "sensitivity", paste0("harmonised_", outcome_label, ".tsv")),
    file.path(
      "..", "MR", "MR_TIBIAL_singleSNP_sharedHits_to_CAD",
      paste0("harmonised_", outcome_label, ".tsv")
    )
  )
  cached_harmonised <- cached_harmonised[file.exists(cached_harmonised)]

  if (length(cached_harmonised) > 0) {
    message("Using locked harmonised data for ", outcome_label, ": ", cached_harmonised[1])
    harmonised <- as.data.frame(fread(cached_harmonised[1]))
    harmonised$outcome <- outcome_name
    harmonised$id.outcome <- outcome_id
    if (!("mr_keep" %in% names(harmonised))) {
      harmonised$mr_keep <- TRUE
    }
    harmonised <- harmonised[harmonised$mr_keep, ]
  } else {
    message("Extracting outcome data for ", outcome_label, " (", outcome_id, ")")
    outcome <- extract_outcome_data(snps = exp_fmt$SNP, outcomes = outcome_id)
    if (nrow(outcome) == 0) {
      stop("No outcome rows extracted for ", outcome_label, ".")
    }

    outcome$outcome <- outcome_name
    outcome$id.outcome <- outcome_id

    harmonised <- harmonise_data(exp_fmt, outcome, action = 2)
    harmonised <- harmonised[harmonised$mr_keep, ]
  }
  if (nrow(harmonised) == 0) {
    stop("No SNPs kept after harmonisation for ", outcome_label, ".")
  }

  mr_or <- read_locked_mr_table(
    file_names = c(
      paste0("MR_results_", outcome_label, ".tsv"),
      "MR_results_all_outcomes.tsv"
    ),
    outcome_label = outcome_label,
    label = "primary MR"
  )
  if (!is.null(mr_or) && "outcome_label" %in% names(mr_or)) {
    mr_or <- mr_or[mr_or$outcome_label == outcome_label, ]
  }
  if (is.null(mr_or) || nrow(mr_or) == 0) {
    mr_res <- mr(harmonised)
    mr_or <- generate_odds_ratios(mr_res)
  }

  singlesnp <- read_locked_mr_table(
    file_names = c(
      paste0("SENS_singlesnp_", outcome_label, ".tsv"),
      paste0("MR_singlesnp_", outcome_label, ".tsv")
    ),
    outcome_label = outcome_label,
    label = "single-SNP"
  )
  if (is.null(singlesnp) || nrow(singlesnp) == 0) {
    singlesnp <- generate_odds_ratios(mr_singlesnp(harmonised))
  }

  heterogeneity <- read_locked_mr_table(
    file_names = paste0("SENS_heterogeneity_", outcome_label, ".tsv"),
    outcome_label = outcome_label,
    label = "heterogeneity"
  )
  if (is.null(heterogeneity) || nrow(heterogeneity) == 0) {
    heterogeneity <- mr_heterogeneity(harmonised)
  }

  pleiotropy <- mr_pleiotropy_test(harmonised)
  leaveoneout <- read_locked_mr_table(
    file_names = paste0("SENS_leaveoneout_", outcome_label, ".tsv"),
    outcome_label = outcome_label,
    label = "leave-one-out"
  )
  if (is.null(leaveoneout) || nrow(leaveoneout) == 0) {
    leaveoneout <- mr_leaveoneout(harmonised)
  }

  list(
    harmonised = harmonised,
    mr = mr_or,
    singlesnp = singlesnp,
    heterogeneity = heterogeneity,
    pleiotropy = pleiotropy,
    leaveoneout = leaveoneout
  )
}

calc_strength <- function(dat, outcome_label) {
  outcome_label_value <- outcome_label
  dt <- as.data.table(dat)
  dt <- dt[mr_keep == TRUE]
  dt <- unique(dt, by = "SNP")
  dt[, samplesize.exposure := n_exp]
  dt[, t_stat := beta.exposure / se.exposure]
  dt[, df := samplesize.exposure - 2]
  dt[, R2_partial := (t_stat^2) / ((t_stat^2) + df)]
  dt[, F_stat_wald := t_stat^2]
  dt[, outcome_label := outcome_label_value]
  dt[, .(
    outcome_label,
    SNP,
    beta.exposure,
    se.exposure,
    samplesize.exposure,
    t_stat,
    R2_partial,
    F_stat_wald
  )]
}

run_steiger_safe <- function(dat, outcome_label) {
  outcome_label_value <- outcome_label
  dt <- dat
  if (!("samplesize.exposure" %in% names(dt))) dt$samplesize.exposure <- n_exp
  if (!("samplesize.outcome" %in% names(dt))) dt$samplesize.outcome <- n_out

  out <- tryCatch(
    {
      st <- steiger_filtering(dt)
      as.data.table(st)[, outcome_label := outcome_label_value][]
    },
    error = function(e) {
      message("Steiger filtering failed for ", outcome_label, ": ", e$message)
      data.table(outcome_label = outcome_label_value, note = e$message)
    }
  )
  out
}

run_mr_raps_safe <- function(dat, outcome_label) {
  cached_raps <- c(
    file.path(data_dir, paste0("SENS_mr_raps_simple_", outcome_label, ".tsv")),
    file.path(data_dir, paste0("SENS_mr_raps_", outcome_label, ".tsv")),
    file.path(data_dir, "sensitivity", paste0("SENS_mr_raps_simple_", outcome_label, ".tsv")),
    file.path(data_dir, "sensitivity", paste0("SENS_mr_raps_", outcome_label, ".tsv")),
    file.path(
      "..", "MR", "MR_TIBIAL_singleSNP_sharedHits_to_CAD",
      paste0("SENS_mr_raps_simple_", outcome_label, ".tsv")
    ),
    file.path(
      "..", "MR", "MR_TIBIAL_singleSNP_sharedHits_to_CAD",
      paste0("SENS_mr_raps_", outcome_label, ".tsv")
    )
  )
  cached_raps <- cached_raps[file.exists(cached_raps)]
  if (length(cached_raps) > 0) {
    message("Using locked MR-RAPS results for ", outcome_label, ": ", paste(basename(cached_raps), collapse = ", "))
    cached <- rbindlist(lapply(cached_raps, fread), fill = TRUE)
    cached[, outcome_label := outcome_label]
    cached[, method := ifelse(
      grepl("simple", method, ignore.case = TRUE),
      "MR-RAPS simple robust",
      "MR-RAPS overdispersed robust"
    )]
    cached <- unique(cached, by = c("outcome_label", "method"))
    return(cached[, .(
      outcome_label,
      method,
      nsnp,
      b,
      se,
      p,
      OR,
      OR_lci95,
      OR_uci95
    )])
  }

  if (!requireNamespace("mr.raps", quietly = TRUE)) {
    message("Package mr.raps is not installed; skipping MR-RAPS for ", outcome_label, ".")
    return(data.table(
      outcome_label = outcome_label,
      method = c("MR-RAPS simple robust", "MR-RAPS overdispersed robust"),
      nsnp = nrow(dat),
      b = NA_real_,
      se = NA_real_,
      p = NA_real_,
      OR = NA_real_,
      OR_lci95 = NA_real_,
      OR_uci95 = NA_real_
    ))
  }

  dt <- as.data.table(dat)[mr_keep == TRUE]
  dt <- unique(dt, by = "SNP")
  bx <- dt$beta.exposure
  by <- dt$beta.outcome
  sx <- dt$se.exposure
  sy <- dt$se.outcome

  fit_simple <- mr.raps::mr.raps.simple.robust(
    b_exp = bx, b_out = by, se_exp = sx, se_out = sy
  )
  fit_over <- mr.raps::mr.raps.overdispersed.robust(
    b_exp = bx, b_out = by, se_exp = sx, se_out = sy
  )

  format_fit <- function(fit, method) {
    b <- as.numeric(fit$beta.hat)
    se <- as.numeric(fit$beta.se)
    p <- 2 * pnorm(abs(b / se), lower.tail = FALSE)
    data.table(
      outcome_label = outcome_label,
      method = method,
      nsnp = nrow(dt),
      b = b,
      se = se,
      p = p,
      OR = exp(b),
      OR_lci95 = exp(b - 1.96 * se),
      OR_uci95 = exp(b + 1.96 * se)
    )
  }

  rbind(
    format_fit(fit_simple, "MR-RAPS simple robust"),
    format_fit(fit_over, "MR-RAPS overdispersed robust")
  )
}

plot_methods_forest <- function(mr_table, title_text) {
  keep_methods <- c("Inverse variance weighted", "Weighted median")
  d <- as.data.table(mr_table)[method %in% keep_methods]
  d[, method := factor(method, levels = rev(keep_methods))]
  ggplot(d, aes(x = method, y = or)) +
    geom_hline(yintercept = 1, linetype = 2) +
    geom_point(size = 2) +
    geom_errorbar(aes(ymin = or_lci95, ymax = or_uci95), width = 0.15) +
    coord_flip() +
    labs(x = NULL, y = "Odds ratio (95% CI)", title = NULL) +
    theme_bw(base_size = 12)
}

plot_leave_one_out <- function(loo_table, title_text) {
  d <- as.data.table(loo_table)
  if (!("SNP" %in% names(d))) {
    stop("Leave-one-out table must contain an SNP column.")
  }
  d <- d[!is.na(b) & !is.na(se)]
  d[, `:=`(
    lower = b - 1.96 * se,
    upper = b + 1.96 * se,
    is_all = SNP == "All"
  )]
  snp_levels <- c("All", setdiff(rev(d$SNP), "All"))
  d[, SNP := factor(SNP, levels = snp_levels)]

  ggplot(d, aes(x = b, y = SNP)) +
    geom_vline(xintercept = 0, linetype = 2) +
    geom_errorbar(
      aes(xmin = lower, xmax = upper, color = is_all),
      orientation = "y",
      width = 0.12,
      linewidth = 0.6
    ) +
    geom_point(aes(color = is_all), size = 2.2) +
    scale_color_manual(values = c(`FALSE` = "black", `TRUE` = "red"), guide = "none") +
    labs(title = title_text, x = "Beta (log OR)", y = NULL) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold"))
}

exp_fmt <- read_exposure(eqtl_file, iv_snps)
fwrite(as.data.table(exp_fmt), file.path(result_dir, "MR_exposure_IVs.tsv"), sep = "\t")

instrument_source <- as.data.table(exp_fmt)[, .(
  SNP,
  effect_allele.exposure,
  other_allele.exposure,
  beta.exposure,
  se.exposure,
  pval.exposure
)][, `:=`(
  exposure_source = "GTEx Artery Tibial BAG2 eQTL query",
  selection_basis = "Locked instruments from upstream BAG2 locus coloc/coloc.susie support; see script 10 summaries"
)]
fwrite(instrument_source, file.path(result_dir, "BAG2_tibial_MR_instrument_source.tsv"), sep = "\t")

mr_outputs <- list()
for (i in seq_len(nrow(outcomes))) {
  label <- outcomes$outcome_label[i]
  mr_outputs[[label]] <- run_one_outcome(
    exp_fmt = exp_fmt,
    outcome_id = outcomes$id[i],
    outcome_label = label,
    outcome_name = outcomes$outcome_name[i]
  )

  fwrite(as.data.table(mr_outputs[[label]]$harmonised),
         file.path(result_dir, paste0("MR_harmonised_", label, ".tsv")), sep = "\t")
  fwrite(as.data.table(mr_outputs[[label]]$mr),
         file.path(result_dir, paste0("MR_primary_results_", label, ".tsv")), sep = "\t")
  fwrite(as.data.table(mr_outputs[[label]]$singlesnp),
         file.path(result_dir, paste0("MR_singleSNP_", label, ".tsv")), sep = "\t")
  fwrite(as.data.table(mr_outputs[[label]]$heterogeneity),
         file.path(result_dir, paste0("MR_heterogeneity_", label, ".tsv")), sep = "\t")
  fwrite(as.data.table(mr_outputs[[label]]$pleiotropy),
         file.path(result_dir, paste0("MR_egger_intercept_", label, ".tsv")), sep = "\t")
  fwrite(as.data.table(mr_outputs[[label]]$leaveoneout),
         file.path(result_dir, paste0("MR_leave_one_out_", label, ".tsv")), sep = "\t")
}

primary <- rbindlist(lapply(names(mr_outputs), function(label) {
  as.data.table(mr_outputs[[label]]$mr)[, outcome_label := label][]
}), fill = TRUE)
fwrite(primary, file.path(result_dir, "TableS4A_MR_primary_results.tsv"), sep = "\t")

sensitivity <- rbindlist(
  list(
    heterogeneity = rbindlist(lapply(names(mr_outputs), function(label) {
      as.data.table(mr_outputs[[label]]$heterogeneity)[, outcome_label := label][]
    }), fill = TRUE),
    pleiotropy = rbindlist(lapply(names(mr_outputs), function(label) {
      as.data.table(mr_outputs[[label]]$pleiotropy)[, outcome_label := label][]
    }), fill = TRUE),
    leaveoneout = rbindlist(lapply(names(mr_outputs), function(label) {
      as.data.table(mr_outputs[[label]]$leaveoneout)[, outcome_label := label][]
    }), fill = TRUE)
  ),
  fill = TRUE,
  idcol = "analysis"
)
fwrite(sensitivity, file.path(result_dir, "TableS4B_MR_sensitivity_results.tsv"), sep = "\t")

strength <- rbindlist(lapply(names(mr_outputs), function(label) {
  calc_strength(mr_outputs[[label]]$harmonised, label)
}), fill = TRUE)
fwrite(strength, file.path(result_dir, "TableS4C_instrument_strength.tsv"), sep = "\t")

steiger <- rbindlist(lapply(names(mr_outputs), function(label) {
  run_steiger_safe(mr_outputs[[label]]$harmonised, label)
}), fill = TRUE)
fwrite(steiger, file.path(result_dir, "TableS4C_steiger_directionality.tsv"), sep = "\t")

raps <- rbindlist(lapply(names(mr_outputs), function(label) {
  run_mr_raps_safe(mr_outputs[[label]]$harmonised, label)
}), fill = TRUE)
fwrite(raps, file.path(result_dir, "TableS4D_MR_RAPS.tsv"), sep = "\t")

forest_spa <- plot_methods_forest(mr_outputs$SPA$mr, "BAG2 tibial eQTL to CAD (SPA)")
save_pdf(forest_spa, file.path(figure_dir, "Figure3A_MR_methods_forest_SPA.pdf"), width = 6, height = 4)

loo_spa <- mr_leaveoneout_plot(mr_outputs$SPA$leaveoneout)[[1]] +
  theme_bw(base_size = 12) +
  labs(title = NULL, x = "Beta (log OR)", y = NULL)

save_pdf(loo_spa, file.path(figure_dir, "FigureS6A_leave_one_out_SPA.pdf"), width = 7, height = 5)

message("MR primary and sensitivity workflow complete.")
