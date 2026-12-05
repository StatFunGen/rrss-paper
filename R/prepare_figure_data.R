# build the data folder of each figure from figure_data, keeping only what the figure notebooks draw
# Rscript R/prepare_figure_data.R             copy from figure_data, then slim
# Rscript R/prepare_figure_data.R --in-place  slim the data folders as they are
suppressPackageStartupMessages(library(tidyverse))
in_place <- "--in-place" %in% commandArgs(TRUE)

# fine-mapping case: variants beyond the plotted window, 150 variants around the credible sets and lead, are set to NA
slim_case <- function(case) {
  cs_idx <- function(fit) sort(unique(unlist(fit$sets$cs)))
  z <- case$z; fits <- case$fits
  top <- which.max(abs(z))
  anchor <- c(cs_idx(fits$susie_rss_res), cs_idx(fits$susie_eb_res), top)
  keep <- seq_along(z) >= max(1, min(anchor) - 150) & seq_along(z) <= min(length(z), max(anchor) + 150)
  blank <- function(x) replace(x, !keep, NA)
  out <- list(z = blank(z), sketch_ld_top = unname(blank(case$sketch_ld_top)), insample_ld_top = unname(blank(case$insample_ld_top)),
              fits = map(fits, ~ list(pip = unname(blank(.x$pip)), sets = list(cs = .x$sets$cs))))
  rss <- fits$susie_rss_res
  out$n_effects <- if (!is.null(rss$alpha)) nrow(rss$alpha) else case$n_effects
  trace <- if (!is.null(rss$trace)) rss$trace$alpha else case$trace
  if (!is.null(trace))
    out$trace <- trace %>% filter(iteration %in% c(1, 2, 7, 50), keep[variable]) %>% select(iteration, effect, variable, alpha)
  out
}

# AD locus: variants within 20 kb of the credible sets and xQTL inclusion variants
slim_ad_locus <- function(loc) {
  sig <- c(loc$pip_df$pos[loc$pip_df$cs != "0"], loc$ev$pos[!is.na(loc$ev$incl)])
  lim <- range(sig, na.rm = TRUE) + c(-20000, 20000)
  inside <- function(d) filter(d, pos >= lim[1], pos <= lim[2])
  list(sid = loc$sid, bid = loc$bid, reg = loc$reg,
       pip_df = inside(loc$pip_df) %>% select(pos, PIP, cs, method),
       ss = inside(loc$ss) %>% select(pos, logp),
       ev = inside(loc$ev) %>% select(pos, cv2f, vcp_max, incl))
}

# QC method locus: variants within 10 kb of credible set variants or PIP of at least 0.01
slim_qc_locus <- function(loc) {
  keep <- loc$pip_df$pos[loc$pip_df$cs != "0" | loc$pip_df$PIP >= 0.01]
  lim <- c(max(min(keep) - 10000, loc$reg$start), min(max(keep) + 10000, loc$reg$end))
  list(sid = loc$sid, bid = loc$bid, reg = loc$reg,
       pip_df = filter(loc$pip_df, pos >= lim[1], pos <= lim[2]) %>% select(pos, PIP, cs, method),
       ss = filter(loc$ss, pos >= lim[1], pos <= lim[2]) %>% select(pos, logp))
}

adam10_window <- c(58550000, 58900000)
in_adam10 <- function(d) filter(d, pos >= adam10_window[1], pos <= adam10_window[2])

slim <- list(
  Fig5E.UKB_Case_Example = slim_case,
  FigS11C.UKB_Case_Examples_Supp = function(x) list(supp_1 = slim_case(x$supp_1)),
  UKB_Power_Cases = function(x) {
    x <- filter(x, unit == "chr5_175313842_176069996.RDW") %>% arrange(idx)
    cs_idx <- function(m) which(x[[paste0("cs_", m)]] > 0)
    anchor <- c(cs_idx("rss"), cs_idx("rrss"), which.max(abs(x$z)))
    keep <- x$idx >= max(1, min(anchor) - 150) & x$idx <= min(nrow(x), max(anchor) + 150)
    x %>% select(unit, idx, z, r_ref, r_insample, starts_with("pip_"), starts_with("cs_")) %>%
      mutate(across(c(z, r_ref, r_insample, starts_with("pip_")), ~ replace(.x, !keep, NA)))
  },
  Fig6C.AD_GWAS_Differing_Loci = function(x) map(x, slim_ad_locus),
  Fig6D.AD_GWAS_Multi_CS_Loci = function(x) {
    shown <- intersect(names(x), c("AD_Bellenguez_main_2026.chr16_81293081_82644764", "AD_Bellenguez_2022.chr19_90949_1507536"))
    map(x[shown], slim_ad_locus)
  },
  FigS13C.AD_GWAS_Additional_Loci = function(x) map(x, slim_ad_locus),
  FigS1.AD_GWAS_QC_Methods_Examples = function(x) map(x, slim_qc_locus),
  FigS14.ADAM10_CARMA_Locus = function(x)
    list(pip_df = in_adam10(x$pip_df) %>% filter(method %in% c("CARMA", "SuSiE-RSS", "SuSiE-rRSS")) %>% select(pos, PIP, cs, method),
         ss = in_adam10(x$ss) %>% select(pos, logp)),
  FigS14D.ADAM10_EADB_Noproxy_Locus = function(x)
    list(pip_df = in_adam10(x$pip_df) %>% select(pos, PIP, cs, method), ss = in_adam10(x$ss) %>% select(pos, logp)),
  FigED2.APOE_PIP_SuSiE_vs_rRSS_Rerun_Stages = function(x) {
    lim <- range(c(x$pos[x$cs != 0], 44908684, 44908822)) + c(-20000, 20000)
    x %>% filter(pos >= lim[1], pos <= lim[2]) %>% select(study, stage, ser_fallback, pos, PIP, cs)
  },
  FigED3.AD_GWAS_Multi_CS_Catalog = function(x)
    x %>% group_by(block_id) %>%
      filter(pos >= min(pos[cs != 0 | PIP >= 0.01]) - 10000, pos <= max(pos[cs != 0 | PIP >= 0.01]) + 10000) %>%
      ungroup() %>% select(block_id, gene, study, n_cs, pos, PIP, cs),
  FigS12B.AD_GWAS_CS_Top_Variant_Marginal_P = function(x) select(x, region, marginal_mlog10p),
  COJO.SuSiE_RSS_vs_rRSS_Joint = function(x) select(x, method, group, locus, marginal_mlog10p, joint_mlog10p),
  Fig6FG.AD_GWAS_COJO_Joint_SubGWS = function(x) select(x, study, block_id, cs, marginal_mlog10p, joint_mlog10p, change),
  FigS10_v2.ADSP_UKB_PIP_CS_Variants = function(x)
    x %>% mutate(file = as.integer(factor(file))) %>% select(prop, file, pip_insample, pip_estimated, pip_true_weight, causal_variant),
  Fig4A_v2.ADSP_UKB_Weight_Estimation = function(x) select(x, model, weight, omega),
  Fig4C_v2.AFR_EUR_Weight_Estimation = function(x) select(x, model, weight, omega),
  FigS9D_v2.AFR_EUR_Hetero_Weight_Estimation = function(x) select(x, model, weight, omega),
  GTEx_SuSiE_inf_Example_kg4_Variants = function(x) select(x, idx, logp, causal),
  GTEx_SuSiE_inf_Example_kg4_PIP = function(x)
    x %>% filter(method %in% c("insample_inf", "susie_inf", "susie_inf_rrss")) %>% select(method, idx, pip_final, cs_final),
  GTEx_SuSiE_inf_Example_kg4_Summary = function(x) select(x, method, n_cs_final, true_cs_final, ser_fallback),
  Supp.RSparsePro_Coverage_GTEx_Sets = function(x)
    x %>% filter(total_var_number == 1, ncp_num %in% c(16, 24)) %>% select(total_var_number, ncp_num, coverage, below)
)

files <- list.files(c("Main_Figures", "Extended_Data_Figures", "Supplementary_Figures"), "[.]rds$", recursive = TRUE, full.names = TRUE)
files <- files[basename(dirname(files)) == "data"]
for (f in files) {
  name <- sub("[.]rds$", "", basename(f))
  src <- if (in_place) f else file.path("figure_data", basename(f))
  if (!file.exists(src)) { message("not in figure_data: ", f); next }
  x <- readRDS(src)
  if (!is.null(slim[[name]])) x <- slim[[name]](x)
  # rewrite only when the content changed, so unchanged files stay as committed
  if (file.exists(f) && isTRUE(all.equal(readRDS(f), x))) next
  saveRDS(x, f)
  cat("updated", f, "\n")
}
