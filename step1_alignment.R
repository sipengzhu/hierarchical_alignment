library(dplyr)
library(psych)
library(effectsize)
library(ggsegSchaefer)
library(ggseg)
library(ggplot2)
library(patchwork)
library(tidyr)

options(stringsAsFactors = FALSE)

# 1. Configuration

wd <- getwd()
out_dir <- sprintf("%s/s1_alignment", wd)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

atlas_name <- "Schaefer400"

atlas <- read.csv(sprintf("%s/sourcedata/%s.csv", wd, atlas_name), row.names = 1)
sarank <- atlas$sa_rank

source(sprintf("%s/functions/spin/perm.sphere.p.R", wd))
perm_id_full <- readRDS(sprintf("%s/functions/spin/schaefer400_sphericalrotations_N10000.rds", wd))

# 2. Group-level hierarchical alignment

compute_state_mean <- function(data, state) {
  state_cols <- data[, sub("_.*", "", colnames(data)) == state, drop = FALSE]
  mdata <- rowMeans(state_cols)

  ct <- psych::corr.test(x = mdata, y = sarank, method = "spearman")
  rho_val <- ct$r
  ci_lower <- ct$ci[, "lower"]
  ci_upper <- ct$ci[, "upper"]

  pspin_val <- perm.sphere.p(sarank, mdata, perm_id_full, corr.type = 'spearman')

  result <- data.frame(value = mdata,
    region = atlas$label_7network,
    sarank = sarank)

  return(list(mdata = mdata,
    rho = rho_val,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    pspin = pspin_val,
    result = result))
}

plot_brain_corr <- function(data, min, max, rho, pspin, state = NULL) {
  pspin_lab <- ifelse(round(pspin, 4) == 0, "< 0.0001", paste0("= ", sprintf("%.4f", pspin)))
  title_scatter <- paste0("rho = ", sprintf("%.2f", rho), "; Pspin ", pspin_lab)
  p_brain <- ggplot() +
    geom_brain(data = data, mapping = aes(fill = value),
      colour = "black",
      show.legend = FALSE, hemi = "left",
      atlas = schaefer7_400) +
    paletteer::scale_fill_paletteer_c("grDevices::RdYlBu", limits = c(min, max), direction = 1, na.value = NA) +
    labs(title = state) +
    theme_void(base_size = 8) +
    theme(plot.title = element_text(hjust = 0.5, vjust = 0.5, size = 10, margin = margin(b = 10)),
      plot.margin = margin(t = 10),
      plot.title.position = "panel")

  p_corr <- ggplot(data, aes(x = sarank, y = value)) +
    geom_point(shape = 21, size = 0.2, aes(color = value, fill = value)) +
    paletteer::scale_color_paletteer_c("grDevices::RdYlBu", limits = c(min, max), direction = 1) +
    paletteer::scale_fill_paletteer_c("grDevices::RdYlBu", limits = c(min, max), direction = 1) +
    geom_smooth(method = "lm", se = TRUE, col = "black", linewidth = 0.5 / .pt) +
    labs(x = "S-A Axis Rank", y = "FC Strength", title = title_scatter) +
    coord_cartesian(ylim = c(min, max)) +
    theme_classic(base_size = 8) +
    theme(legend.position = "none",
      plot.title = element_text(hjust = 0.5, size = 8))

  free(p_brain) / free(p_corr)
}

load(sprintf("%s/sourcedata/fcmats_%s.rdata", wd, atlas_name))

fcs <- as.data.frame(sapply(mats, function(mat) rowMeans(mat)))

fcs_hc <- compute_state_mean(fcs, "HC")
fcs_doc <- compute_state_mean(fcs, "DoC")
fcs_awake <- compute_state_mean(fcs, "Awake")
fcs_deep <- compute_state_mean(fcs, "Deep")
fcs_wake <- compute_state_mean(fcs, "Wake")
fcs_n2 <- compute_state_mean(fcs, "N2")

save(fcs_hc, fcs_doc, fcs_awake, fcs_deep, fcs_wake, fcs_n2,
  file = sprintf("%s/mean-alignment.rdata", out_dir))

create_stats_summary <- function(...) {
  states <- list(...)
  state_names <- names(states)

  stats_df <- do.call(rbind, lapply(seq_along(states), function(i) {
    data.frame(
      state = state_names[i],
      rho = round(states[[i]]$rho, 2),
      ci_lower = round(states[[i]]$ci_lower, 2),
      ci_upper = round(states[[i]]$ci_upper, 2),
      pspin = states[[i]]$pspin,
      stringsAsFactors = FALSE
    )
  }))

  stats_df$pspin_formatted <- ifelse(
    round(stats_df$pspin, 4) == 0,
    "< 0.0001",
    sprintf("%.4f", stats_df$pspin)
  )

  stats_df$ci_95 <- sprintf("[%.2f, %.2f]", stats_df$ci_lower, stats_df$ci_upper)

  return(stats_df)
}

stats_summary <- create_stats_summary(
  HC = fcs_hc,
  DoC = fcs_doc,
  Awake = fcs_awake,
  Deep = fcs_deep,
  Wake = fcs_wake,
  N2 = fcs_n2
)

print(stats_summary)

write.csv(stats_summary,
  file = sprintf("%s/stats_state-mean.csv", out_dir),
  row.names = FALSE)

# Pathological LOC
min_fcs_patho <- min(fcs_hc$mdata, fcs_doc$mdata)
max_fcs_patho <- max(fcs_hc$mdata, fcs_doc$mdata)
p_fcs_hc <- plot_brain_corr(fcs_hc$result,
  min_fcs_patho, max_fcs_patho,
  fcs_hc$rho, fcs_hc$pspin, "HC")
p_fcs_doc <- plot_brain_corr(fcs_doc$result,
  min_fcs_patho, max_fcs_patho,
  fcs_doc$rho, fcs_doc$pspin, "DoC")
ggsave(sprintf("%s/cp_mfcs-hc.pdf", out_dir), p_fcs_hc, width = 6, height = 6, units = "cm")
ggsave(sprintf("%s/cp_mfcs-doc.pdf", out_dir), p_fcs_doc, width = 6, height = 6, units = "cm")

# Pharmacological LOC
min_fcs_pharm <- min(fcs_awake$mdata, fcs_deep$mdata)
max_fcs_pharm <- max(fcs_awake$mdata, fcs_deep$mdata)
p_fcs_awake <- plot_brain_corr(fcs_awake$result,
  min_fcs_pharm, max_fcs_pharm,
  fcs_awake$rho, fcs_awake$pspin, "Awake")
p_fcs_deep <- plot_brain_corr(fcs_deep$result,
  min_fcs_pharm, max_fcs_pharm,
  fcs_deep$rho, fcs_deep$pspin, "Deep")
ggsave(sprintf("%s/cp_mfcs-awake.pdf", out_dir), p_fcs_awake, width = 6, height = 6, units = "cm")
ggsave(sprintf("%s/cp_mfcs-deep.pdf", out_dir), p_fcs_deep, width = 6, height = 6, units = "cm")

# Physiological LOC
min_fcs_physi <- min(fcs_wake$mdata, fcs_n2$mdata)
max_fcs_physi <- max(fcs_wake$mdata, fcs_n2$mdata)
p_fcs_wake <- plot_brain_corr(fcs_wake$result,
  min_fcs_physi, max_fcs_physi,
  fcs_wake$rho, fcs_wake$pspin, "Wake")
p_fcs_n2 <- plot_brain_corr(fcs_n2$result,
  min_fcs_physi, max_fcs_physi,
  fcs_n2$rho, fcs_n2$pspin, "N2")

ggsave(sprintf("%s/cp_mfcs-wake.pdf", out_dir), p_fcs_wake, width = 6, height = 6, units = "cm")
ggsave(sprintf("%s/cp_mfcs-n2.pdf", out_dir), p_fcs_n2, width = 6, height = 6, units = "cm")

# 3. Individual-level hierarchical alignment

rhos <- sapply(fcs, function(x) cor(x, sarank, method = "spearman"))

alignment <- data.frame(rho = rhos,
  subj = sub(".*_", "", names(rhos)),
  state = sub("_.*", "", names(rhos)))
alignment$state <- factor(alignment$state, levels = c("HC", "DoC", "Awake", "Deep", "Wake", "N2"))
state_colors <- c(
  HC = "#6A3D9A", DoC = "#CAB2D6",
  Awake = "#33A02C", Deep = "#B2DF8A",
  Wake = "#FF7F00", N2 = "#FDBF6F"
)

source(sprintf("%s/functions/compute_comparison_stats.R", wd))

stats_patho <- compute_comparison_stats(alignment, c("HC", "DoC"), value = "rho", paired = FALSE)
stats_pharm <- compute_comparison_stats(alignment, c("Awake", "Deep"), value = "rho", paired = TRUE)
stats_physi <- compute_comparison_stats(alignment, c("Wake", "N2"), value = "rho", paired = TRUE)

stats_table <- bind_rows(stats_patho, stats_pharm, stats_physi)
stats_table
write.csv(stats_table, sprintf("%s/stats_t.csv", out_dir), row.names = FALSE)

source(sprintf("%s/functions/plot_box.R", wd))

minvalue <- min(alignment$rho)
maxvalue <- max(alignment$rho)

p_patho <- plot_box(alignment, c("HC", "DoC"), value = "rho", paired = FALSE,
  ylow = -0.6, yhigh = 0.4, ybreak = 0.2,
  minvalue = minvalue, maxvalue = maxvalue,
  y_title = "Hierarchical Alignment")
p_pharm <- plot_box(alignment, c("Awake", "Deep"), value = "rho", paired = TRUE,
  ylow = -0.6, yhigh = 0.4, ybreak = 0.2,
  minvalue = minvalue, maxvalue = maxvalue,
  y_title = "")
p_physi <- plot_box(alignment, c("Wake", "N2"), value = "rho", paired = TRUE,
  ylow = -0.6, yhigh = 0.4, ybreak = 0.2,
  minvalue = minvalue, maxvalue = maxvalue,
  y_title = "")

p_box_all <- p_patho | p_pharm | p_physi
p_box_all
ggsave(sprintf("%s/box_alignment.pdf", out_dir), p_box_all, width = 15, height = 6, units = "cm")
