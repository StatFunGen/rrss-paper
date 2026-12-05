# Shared paths and helpers for the post_processing notebooks.
# Every notebook starts with source("../../R/utils.R"), run from its own folder two levels below the repo root.

suppressPackageStartupMessages(library(tidyverse))

# keep the dplyr versions when MASS or ensembldb are attached later
filter <- dplyr::filter
select <- dplyr::select
if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

# paths
repo_dir <- normalizePath("../..")
# analysis results written by the notebooks in analysis/; set RRSS_RESULT_DIR to their folder
result_dir <- Sys.getenv("RRSS_RESULT_DIR", file.path(repo_dir, "2026_output"))
# project folder holding result_dir, the CARMA example inputs and the gene annotation table
project_dir <- dirname(result_dir)
# plot-ready data read by the figure notebooks
data_dir <- file.path(repo_dir, "figure_data")
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

# file paths under result_dir or project_dir are saved relative to that folder
relative_paths <- function(x) {
  if (is.character(x)) {
    for (d in paste0(sub("/$", "", c(result_dir, project_dir)), "/")) {
      hit <- !is.na(x) & startsWith(x, d)
      x[hit] <- substring(x[hit], nchar(d) + 1)
    }
  } else if (is.factor(x)) {
    levels(x) <- relative_paths(levels(x))
  } else if (is.list(x)) {
    x[] <- lapply(x, relative_paths)
  }
  x
}

# save_data(df, "Fig2D.LD_Sketch_MSE") writes figure_data/<name>.rds, plus a .csv copy for flat data frames
save_data <- function(x, name,
                      csv = is.data.frame(x) && !any(vapply(x, is.list, logical(1))),
                      dir = data_dir) {
  x <- relative_paths(x)
  saveRDS(x, file.path(dir, paste0(name, ".rds")))
  if (csv) write_csv(x, file.path(dir, paste0(name, ".csv")))
  invisible(file.path(dir, paste0(name, ".rds")))
}

load_data <- function(name, dir = data_dir) readRDS(file.path(dir, paste0(name, ".rds")))

# method names, in display order, for the simulation benchmarks
pal_qc <- c(
  "SuSiE-rRSS"      = "#B24745",
  "SuSiE-RSS"       = "#0072B2",
  "CARMA"           = "#167552",
  "RSparsePro"      = "#6857A1",
  "DENTIST + RAISS" = "#737373",
  "SLALOM + RAISS"  = "#C89B32"
)
# allele flip benchmark: kriging takes the place of SuSiE-rRSS
pal_kriging <- c("Kriging" = "#B24745", pal_qc[-1])
# LD sketch vs random subset of individuals
pal_ld_resource <- c("LD Sketch" = "#B24745", "Random Subset" = "#167552")
pal_sketch_dim <- c(
  "SuSiE-RSS (In-sample LD)" = "#164B70",
  "SuSiE-rRSS (sketch)"      = "#B24745",
  "SuSiE-rRSS (subset)"      = "#CA705E",
  "SuSiE-RSS (sketch)"       = "#0072B2",
  "SuSiE-RSS (subset)"       = "#56B4E9"
)
# regions whose credible sets changed or fell back to SER
pal_cs_change <- c("Different" = "#B24745", "SER fallback" = "#C89B32")
# meta-analysis weights
pal_meta_adsp_ukb <- c("SuSiE-rRSS" = "#B24745", "Oracle" = "#167552",
                       "ADSP only"  = "#3989AD", "UKB only" = "#C89B32")
pal_meta_afr_eur  <- c("SuSiE-rRSS" = "#B24745", "Oracle" = "#167552",
                       "AFR only"   = "#3989AD", "EUR only" = "#C89B32")
# AD GWAS regions by credible set change, and by number of credible sets
pal_region_cat <- c(
  "SuSiE-RSS"         = "#0072B2",
  "Same as SuSiE-RSS" = "#E6BDB9",
  "Different"         = "#C67C74",
  "SER fallback"      = "#C92E36"
)
pal_cs_number <- c("0 CS" = "grey80", "1 CS" = "#3989AD", "Multiple CS" = "#C89B32")

parse_h2g <- function(x) as.numeric(str_remove(as.character(x), "^h2g_?"))

# power and FDR of one simulation cell, pooled over its replicate rows
# 95% CI from B bootstrap resamples of the rows; needs causal_k (a copy of total_var_number)
# FDR is NA when the cell has no credible set
boot_cell <- function(d, key = NULL, B = 1000) {
  R   <- nrow(d)
  pow <- sum(d$true_var_number) / sum(d$causal_k)
  fdn <- sum(d$total_set_number)
  fdr <- if (fdn == 0) NA_real_ else 1 - sum(d$true_set_number) / fdn
  idx <- matrix(sample.int(R, R * B, replace = TRUE), nrow = R)
  pw  <- numeric(B); fd <- numeric(B)
  for (b in seq_len(B)) {
    s     <- d[idx[, b], ]
    pw[b] <- sum(s$true_var_number) / sum(s$causal_k)
    den   <- sum(s$total_set_number)
    fd[b] <- if (den == 0) NA_real_ else 1 - sum(s$true_set_number) / den
  }
  qp <- quantile(pw, c(.025, .975), names = FALSE, na.rm = TRUE)
  qf <- quantile(fd, c(.025, .975), names = FALSE, na.rm = TRUE)
  tibble(R = R,
         power = pow, power_lo = qp[1], power_hi = qp[2],
         FDR   = fdr, FDR_lo   = qf[1], FDR_hi   = qf[2])
}

# 95% percentile interval of the finite values
.q <- function(x) { x <- x[is.finite(x)]; if (!length(x)) c(NA_real_, NA_real_) else quantile(x, c(.025, .975), names = FALSE) }

# as boot_cell() for the mixed LD and GTEx EUR runs: uses total_var_number and gives FDR = 0 with no credible set
boot_cell_mix <- function(d, B = 1000) {
  R   <- nrow(d)
  pow <- sum(d$true_var_number) / sum(d$total_var_number)
  fdn <- sum(d$total_set_number)
  fdr <- if (fdn == 0) 0 else 1 - sum(d$true_set_number) / fdn
  idx <- matrix(sample.int(R, R * B, replace = TRUE), nrow = R)
  pw <- fd <- numeric(B)
  for (b in seq_len(B)) {
    s <- d[idx[, b], ]
    pw[b] <- sum(s$true_var_number) / sum(s$total_var_number)
    den   <- sum(s$total_set_number)
    fd[b] <- if (den == 0) NA_real_ else 1 - sum(s$true_set_number) / den
  }
  qp <- .q(pw); qf <- .q(fd)
  tibble(R = R,
         power = pow, power_lo = qp[1], power_hi = qp[2],
         FDR   = fdr, FDR_lo   = qf[1], FDR_hi   = qf[2])
}

# same estimates and resampling as boot_cell_mix(), vectorized over the B resamples
boot_cell_fast <- function(d, B = 1000) {
  R   <- nrow(d)
  idx <- matrix(sample.int(R, R * B, replace = TRUE), nrow = R)
  bs  <- function(x) colSums(matrix(x[idx], nrow = R))
  tv <- bs(d$true_var_number); av <- bs(d$total_var_number)
  ts <- bs(d$true_set_number); as <- bs(d$total_set_number)
  fdn <- sum(d$total_set_number)
  qp <- .q(tv / av); qf <- .q(ifelse(as == 0, NA_real_, 1 - ts / as))
  tibble(R = R,
         power = sum(d$true_var_number) / sum(d$total_var_number), power_lo = qp[1], power_hi = qp[2],
         FDR   = if (fdn == 0) 0 else 1 - sum(d$true_set_number) / fdn, FDR_lo = qf[1], FDR_hi = qf[2])
}

# colocalization replication
read_coloc_records <- function(coloc_dir) {
  files <- list.files(coloc_dir, pattern = "^coloc_.*\\.rds$", full.names = TRUE)
  map_dfr(files, readRDS) %>% filter(is.na(error))
}

# hybrid methods picked by the reliability flag of the eb_mix fit
# eb+SER (SuSiE-rRSS): eb_mix when the flag is FALSE, else SER
# rss+SER: SuSiE-RSS when the flag is FALSE, else SER
add_ser_hybrids <- function(per_record, id_cols = c("gene", "tissue")) {
  decision <- per_record %>% filter(method == "susie_eb_mix_res") %>%
    transmute(across(all_of(id_cols)), use_eb = reliability_flag %in% FALSE)
  eb_ser <- per_record %>%
    filter(method %in% c("susie_eb_mix_res", "susie_ser_res")) %>%
    inner_join(decision, by = id_cols) %>%
    filter((use_eb & method == "susie_eb_mix_res") | (!use_eb & method == "susie_ser_res")) %>%
    mutate(method = "eb+SER") %>% select(-use_eb)
  per_record <- bind_rows(per_record, eb_ser)

  decision <- per_record %>% filter(method == "susie_eb_mix_res") %>%
    transmute(across(all_of(id_cols)), use_rss = reliability_flag %in% FALSE)
  rss_ser <- per_record %>%
    filter(method %in% c("susie_rss_res", "susie_ser_res")) %>%
    inner_join(decision, by = id_cols) %>%
    filter((use_rss & method == "susie_rss_res") | (!use_rss & method == "susie_ser_res")) %>%
    mutate(method = "rss+SER") %>% select(-use_rss)
  bind_rows(per_record, rss_ser)
}

# methods of the main panels, and of the SER fallback ablation
coloc_method_levels <- c("eb+SER", "susie_rss_res", "susie_ser_res")
coloc_method_labels <- c("SuSiE-rRSS", "SuSiE-RSS", "SER")
coloc_method_levels_supp <- c("eb+SER", "susie_eb_mix_res", "rss+SER", "susie_rss_res", "susie_ser_res")
coloc_method_labels_supp <- c("SuSiE-rRSS", "SuSiE-rRSS -SER", "SuSiE-RSS + SER", "SuSiE-RSS", "SER")
coloc_metric_levels <- c("Replication rate", "Non-replication rate")

# pooled replication and non-replication rates
coloc_agg <- function(df, group_vars) {
  df %>% group_by(across(all_of(group_vars))) %>%
    summarize(
      replication_rate     = sum(replicated_insample,  na.rm = TRUE) / sum(n_insample_cs,  na.rm = TRUE),
      non_replication_rate = 1 - sum(replicated_outsample, na.rm = TRUE) / sum(n_outsample_cs, na.rm = TRUE),
      n_pairs              = n(), .groups = "drop")
}
# resample records within each group, B times
coloc_boot <- function(df, group_vars, B = 1000) {
  by_grp <- df %>% group_by(across(all_of(group_vars))) %>% group_split()
  map_dfr(seq_len(B), function(b) {
    resampled <- map_dfr(by_grp, function(d) d[sample.int(nrow(d), nrow(d), replace = TRUE), ])
    coloc_agg(resampled, group_vars) %>% mutate(rep = b)
  })
}
coloc_ci <- function(boot, group_vars) {
  boot %>% group_by(across(all_of(group_vars))) %>%
    summarize(power_lo = quantile(replication_rate,     0.025, na.rm = TRUE),
              power_hi = quantile(replication_rate,     0.975, na.rm = TRUE),
              fdr_lo   = quantile(non_replication_rate, 0.025, na.rm = TRUE),
              fdr_hi   = quantile(non_replication_rate, 0.975, na.rm = TRUE), .groups = "drop")
}

# rates per method, with 95% CI from B bootstrap resamples of the records within each method
coloc_pooled_summary <- function(per_record, B = 1000, seed = 2026) {
  rss_cs <- per_record %>% filter(method == "susie_rss_res") %>%
    select(gene, tissue, n_rss_cs = n_insample_cs)
  per_record <- per_record %>%
    left_join(rss_cs, by = c("gene", "tissue")) %>%
    add_ser_hybrids()

  keep_methods <- c("insample_res", "susie_rss_res", "susie_ser_res",
                    "susie_eb_mix_res", "eb+SER", "rss+SER")
  per_record <- per_record %>% filter(method %in% keep_methods)

  agg_pooled <- coloc_agg(per_record, "method")
  set.seed(seed)
  ci_pooled  <- coloc_ci(coloc_boot(per_record, "method", B = B), "method")
  agg_pooled %>% left_join(ci_pooled, by = "method")
}

# long format of coloc_pooled_summary(): one row per method and metric
coloc_pooled_plot_data <- function(pooled_wide,
                                   levels = coloc_method_levels, labels = coloc_method_labels) {
  pooled_wide %>%
    filter(method %in% levels) %>%
    rename(rep_est = replication_rate, nrep_est = non_replication_rate,
           rep_lo = power_lo, rep_hi = power_hi, nrep_lo = fdr_lo, nrep_hi = fdr_hi) %>%
    pivot_longer(cols = c(rep_est, rep_lo, rep_hi, nrep_est, nrep_lo, nrep_hi),
                 names_to = c("metric", ".value"), names_pattern = "(rep|nrep)_(est|lo|hi)") %>%
    mutate(metric = recode(metric, rep = "Replication rate", nrep = "Non-replication rate"),
           metric = factor(metric, levels = coloc_metric_levels),
           method = factor(method, levels = levels, labels = labels))
}

coloc_strata_label <- c(cs = "Number of SuSiE-RSS CSs", z = "Max |z| quantile")

# rates per method within strata of loci
# by = "cs": number of SuSiE-RSS credible sets (1, 2, 3+); by = "z": quantile bins of the locus max |z|
# 95% CI from B bootstrap resamples of the loci within each method and stratum
coloc_stratified_summary <- function(per_record, by = c("cs", "z"), n_sig_bins = 4,
                                     B = 1000, seed = 2026) {
  by <- match.arg(by)
  per_record <- add_ser_hybrids(per_record)

  # locus max |z| and the SuSiE-RSS credible set count
  per_record <- per_record %>%
    group_by(gene, tissue) %>%
    mutate(max_abs_z = first(na.omit(max_abs_z)),
           susie_rss_n_outsample_cs = n_outsample_cs[method == "susie_rss_res"][1]) %>%
    ungroup()

  # n_sig_bins quantile bins of max |z| over loci, covering the full range
  loci   <- per_record %>% distinct(gene, tissue, max_abs_z) %>% filter(!is.na(max_abs_z))
  qs     <- as.numeric(quantile(loci$max_abs_z, probs = seq(0, 1, length.out = n_sig_bins + 1)))
  qs[1]  <- -Inf; qs[length(qs)] <- Inf
  breaks <- unique(qs)
  zbin_labels <- paste0("Q", seq_len(length(breaks) - 1))

  per_record <- per_record %>%
    mutate(
      z_bin = cut(max_abs_z, breaks = breaks, labels = zbin_labels,
                  right = FALSE, include.lowest = TRUE),
      n_rss_cs_bin = case_when(
        susie_rss_n_outsample_cs == 1 ~ "1 CS",
        susie_rss_n_outsample_cs == 2 ~ "2 CS",
        susie_rss_n_outsample_cs >= 3 ~ "3+ CS",
        TRUE ~ NA_character_),
      n_rss_cs_bin = factor(n_rss_cs_bin, levels = c("1 CS", "2 CS", "3+ CS"))
    ) %>%
    filter(!is.na(n_rss_cs_bin), !is.na(z_bin)) %>%
    mutate(stratum = if (by == "cs") n_rss_cs_bin else z_bin)

  gv  <- c("method", "stratum")
  agg <- coloc_agg(per_record, gv)

  set.seed(seed)
  by_grp <- per_record %>% group_by(across(all_of(gv))) %>% group_split()
  boot <- map_dfr(seq_len(B), function(b) {
    rs <- map_dfr(by_grp, function(d) d[sample.int(nrow(d), nrow(d), replace = TRUE), ])
    coloc_agg(rs, gv)
  })
  ci <- boot %>% group_by(across(all_of(gv))) %>%
    summarize(rep_lo  = quantile(replication_rate,     0.025, na.rm = TRUE),
              rep_hi  = quantile(replication_rate,     0.975, na.rm = TRUE),
              nrep_lo = quantile(non_replication_rate, 0.025, na.rm = TRUE),
              nrep_hi = quantile(non_replication_rate, 0.975, na.rm = TRUE), .groups = "drop")

  agg %>% left_join(ci, by = gv) %>% mutate(stratify_by = by, .before = 1)
}

# long format of coloc_stratified_summary(), with the number of loci per stratum
coloc_stratified_plot_data <- function(tb) {
  plot_df <- tb %>%
    filter(method %in% coloc_method_levels, !is.na(stratum)) %>%
    transmute(method, stratum,
              `Replication rate_est` = replication_rate, `Replication rate_lo` = rep_lo, `Replication rate_hi` = rep_hi,
              `Non-replication rate_est` = non_replication_rate, `Non-replication rate_lo` = nrep_lo, `Non-replication rate_hi` = nrep_hi) %>%
    pivot_longer(-c(method, stratum),
                 names_to = c("metric", ".value"), names_pattern = "(.*)_(est|lo|hi)") %>%
    mutate(metric  = factor(metric, levels = coloc_metric_levels),
           method  = factor(method, levels = coloc_method_levels, labels = coloc_method_labels),
           stratum = fct_drop(stratum)) %>%
    filter(!is.na(est))

  count_lab <- tb %>%
    filter(method == "susie_rss_res", !is.na(stratum)) %>%
    distinct(stratum, n_pairs) %>%
    mutate(stratum = fct_drop(stratum),
           metric  = factor("Replication rate", levels = coloc_metric_levels))

  list(plot_df = plot_df, count_lab = count_lab,
       x_lab = unname(coloc_strata_label[tb$stratify_by[1]]))
}

# -log10 of the two-sided P of a z score, stable for large |z|
z_to_logp <- function(z) -(pnorm(-abs(z), log.p = TRUE) + log(2)) / log(10)

# |z| bins starting at genome-wide significance, relabelled on the -log10 P scale
# -log10 P is monotone in |z|, so only the labels change; tb carries the |z| breaks as attr(, "breaks")
zstart_logp_plot_data <- function(tb) {
  br <- attr(tb, "breaks")
  if (is.null(br)) stop("tb has no 'breaks' attribute; use the *_Zstart_all_methods table")
  lp  <- z_to_logp(br[is.finite(br)])
  fmt <- function(x) ifelse(x < 10, sprintf("%.1f", x), sprintf("%.0f", x))
  L   <- length(lp)
  new <- c(paste0("<", fmt(lp[1])),
           if (L > 1) paste0(fmt(lp[-L]), "–", fmt(lp[-1])),
           paste0("≥", fmt(lp[L])))
  old <- levels(tb$stratum)
  stopifnot(length(old) == length(new))
  tb$stratum <- factor(new[match(as.character(tb$stratum), old)], levels = new)
  sd <- coloc_stratified_plot_data(tb)
  sd$x_lab <- expression(bold("Max " * -log[10] * bolditalic(P)))
  sd$logp_breaks <- lp
  sd$rep_ymax <- 1.06
  sd
}

# AD GWAS
cohort_labels <- c(
  AD_Bellenguez_2022                      = "Bell.",
  AD_Bellenguez_EADB_2022                 = "Bell. EADB",
  AD_Bellenguez_EADI_2022                 = "Bell. EADI",
  AD_Bellenguez_GRACE_2022                = "Bell. GRACE",
  AD_Bellenguez_main_2026                 = "EADB. 2026",
  AD_Bellenguez_nobiobank_2026            = "EADB. 2026 -biobank",
  AD_Bellenguez_noproxy_2026              = "EADB. 2026 -proxy",
  AD_Jansen_2021                          = "Jansen",
  AD_Kunkle_Stage1_2019                   = "Kunkle",
  AD_Wightman_Excluding23andMe_2021       = "Wight. -23",
  AD_Wightman_ExcludingUKBand23andME_2021 = "Wight. -UKB/23",
  AD_Wightman_Full_2021                   = "Wight. full"
)

apoe_block <- "chr19_42346101_46842901"

# AD GWAS fine-mapping output of analysis/
ad_finemap_dir <- file.path(result_dir, "ADGWAS_finemap/AD_GWAS_EUR_rss_L10")

# one row per exported top-locus variant, tagged with its study
read_gwas_tables <- function(folder) {
  files <- list.files(folder, pattern = "\\.gwas\\.top_loci\\.bed\\.gz$", full.names = TRUE)
  map_dfr(files, function(file) {
    study_name <- str_remove(basename(file), "\\.gwas\\.top_loci\\.bed\\.gz$")
    read_delim(file, delim = "\t", show_col_types = FALSE) %>% mutate(study = study_name)
  })
}

# susie fit to one row per variant: position, PIP, credible set
locus_tidy_fit <- function(fit, label = NA_character_) {
  v <- colnames(fit$alpha); pos <- as.integer(str_match(v, "^chr[0-9]+[:_]([0-9]+)")[, 2])
  cs_id <- rep(0L, length(v)); if (!is.null(fit$sets$cs)) for (k in seq_along(fit$sets$cs)) cs_id[fit$sets$cs[[k]]] <- k
  tibble(pos, PIP = as.numeric(fit$pip), cs = factor(cs_id, levels = 0:8), method = label)
}

# AD xQTL evidence rows to cV2F, inclusion score and the max colocalization VCP
locus_evidence <- function(AD_subset) {
  vcp_cols <- names(AD_subset)[str_detect(names(AD_subset), "^Colocalization VCP")]
  # as.matrix() keeps an n x k matrix when n is 1
  vcp_mat  <- as.matrix(mutate(AD_subset[vcp_cols], across(everything(), as.numeric)))
  AD_subset %>%
    transmute(pos = Pos, cv2f = `cV2F score`, incl = `maximum inclusion score`) %>%
    mutate(vcp_max = apply(vcp_mat, 1, function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)),
           n_coloc = rowSums(!is.na(vcp_mat)))
}

# SuSiE-RSS and SuSiE-rRSS fits, GWAS -log10 P and AD xQTL evidence of one block and study
# needs pecotmr (getSumStatsDf)
load_locus <- function(bid, sid, AD_loci,
                       root      = ad_finemap_dir,
                       susie_sub = "AD_GWAS_rss_baseline_r4_L10",
                       ebmix_sub = "AD_GWAS_rss_ebmix_r4_L10") {
  fname   <- paste0(sid, ".", bid, ".gwas_finemap.rds")
  get_fit <- function(f) attributes(readRDS(f))$elementMetadata$susieFit[[1]]
  m   <- str_match(bid, "^chr([0-9XY]+)_([0-9]+)_([0-9]+)$")
  reg <- list(chr = m[, 2], start = as.numeric(m[, 3]), end = as.numeric(m[, 4]))

  ss_f <- file.path(root, ebmix_sub, "output/sumstats", paste0(sid, ".", bid, ".gwas_sumstats.rds"))
  # z from beta / se when the sumstats store no z; leave the P track empty when neither is there
  ss <- tryCatch(getSumStatsDf(readRDS(ss_f)), error = function(e) NULL)
  if (!is.null(ss) && !"z" %in% names(ss) && all(c("beta", "se") %in% names(ss))) ss <- mutate(ss, z = beta / se)
  if (is.null(ss) || !all(c("pos", "z") %in% names(ss))) {
    message("No z in sumstats for ", sid, ".", bid, "; GWAS p track left empty")
    ss <- tibble(pos = numeric(), z = numeric())
  }
  ss <- mutate(ss, logp = z_to_logp(z))

  AD_subset <- AD_loci %>% filter(Chr == as.integer(reg$chr), Pos >= reg$start, Pos <= reg$end)

  list(
    pip_df = bind_rows(
      locus_tidy_fit(get_fit(file.path(root, ebmix_sub, "output/fine_mapping", fname)), "SuSiE-rRSS"),
      locus_tidy_fit(get_fit(file.path(root, susie_sub, "output/fine_mapping", fname)), "SuSiE-RSS")),
    ev  = locus_evidence(AD_subset),
    ss  = select(ss, pos, logp),
    reg = reg, bid = bid, sid = sid
  )
}

# for each credible set of one method, the other method's PIP sum over the same variants
# both methods' rows of pip_df come from the same sumstats, so they match by row order
cs_pip_support <- function(loc, methods = c("SuSiE-RSS", "SuSiE-rRSS")) {
  map_dfr(methods, function(m) {
    o <- setdiff(methods, m)
    a <- filter(loc$pip_df, method == m); b <- filter(loc$pip_df, method == o)
    stopifnot(identical(a$pos, b$pos))
    a %>% mutate(idx = row_number()) %>% filter(cs != "0") %>% group_by(cs) %>%
      summarise(n_variants = n(), pip_sum = sum(PIP), other_pip_sum = sum(b$PIP[idx]),
                other_in_cs = any(b$cs[idx] != "0"), .groups = "drop") %>%
      transmute(sid = loc$sid, bid = loc$bid, method = m, cs = as.character(cs), n_variants, pip_sum,
                other = o, other_pip_sum, other_in_cs)
  })
}

# other QC and fine-mapping methods run on AD GWAS loci
qc_method_labels <- c(carma = "CARMA", dentist_qc = "DENTIST", dentist_raiss = "DENTIST + RAISS",
                      slalom_raiss = "SLALOM + RAISS", rsparsepro = "RSparsePro")

# PIPs and credible sets of the QC methods for one "<study>.<block_id>" unit, in the pip_df format of load_locus()
# positions come from the unit's saved inputs
load_qc_method_pips <- function(unit,
    qc_root = file.path(result_dir, "ADGWAS_QC_methods/result"),
    methods = names(qc_method_labels)) {
  inp <- readRDS(file.path(qc_root, unit, paste0(unit, ".inputs.rds")))
  pos <- inp$sumstat$pos
  map_dfr(methods, function(m) {
    f <- file.path(qc_root, unit, paste0(unit, ".", m, ".rds"))
    if (!file.exists(f)) return(NULL)
    r <- readRDS(f)
    if (!is.null(r$error)) { message(unit, " ", m, ": ", r$error); return(NULL) }
    # RSparsePro keeps its PIPs in its own table
    pip <- r$fit$pip %||% r$fit$rsparsepro$PIP
    if (is.null(pip) || length(pip) != length(pos)) { message(unit, " ", m, ": no PIP of matching length"); return(NULL) }
    cs_id <- rep(0L, length(pos))
    for (k in seq_along(r$fit$sets$cs)) cs_id[r$fit$sets$cs[[k]]] <- k
    tibble(pos, PIP = as.numeric(pip), cs = factor(cs_id, levels = 0:max(8L, cs_id)), method = qc_method_labels[[m]])
  })
}

# 2026 AD GWAS colocalization (TransMap)
# TRUE when word is its own token in the outcome string, so "trans" in "glyco_trans_biomarker" counts but "transcript" does not
outcome_has <- function(outcomes, word)
  str_detect(outcomes, regex(paste0("(^|[^A-Za-z])", word, "([^A-Za-z]|$)"), ignore_case = TRUE))

# one row per colocalized variable: position, VCP, and whether the colocalized outcomes are cis, trans or both
tidy_transmap <- function(tm) {
  tm %>%
    mutate(context = case_when(
      outcome_has(colocalized_outcomes, "cis") & outcome_has(colocalized_outcomes, "trans") ~ "both",
      outcome_has(colocalized_outcomes, "cis")   ~ "cis",
      outcome_has(colocalized_outcomes, "trans") ~ "trans",
      TRUE                                       ~ "neither")) %>%
    select(focal_outcome, cos_id, context, colocalized_variables, colocalized_variables_vcp) %>%
    separate_rows(colocalized_variables, colocalized_variables_vcp, sep = ";\\s*") %>%
    transmute(focal_outcome, cos_id, context,
              variant = str_trim(colocalized_variables),
              chr     = str_match(variant, "^chr([0-9XY]+):")[, 2],
              pos     = as.numeric(str_match(variant, "^chr[0-9XY]+:([0-9]+)")[, 2]),
              vcp     = as.numeric(colocalized_variables_vcp))
}

# rows of tidy_transmap() inside a locus block
locus_transmap <- function(tm_long, reg)
  tm_long %>% filter(chr == as.character(reg$chr), pos >= reg$start, pos <= reg$end)
