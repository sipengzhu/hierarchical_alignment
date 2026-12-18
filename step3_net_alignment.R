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
out_dir <- sprintf("%s/s3_net_alignment", wd)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

atlas_name <- "Schaefer400"
atlas <- read.csv(sprintf("%s/sourcedata/%s.csv", wd, atlas_name), row.names = 1)
sarank <- atlas$sa_rank

source(sprintf("%s/functions/spin/perm.sphere.p.R", wd))
perm_id_full <- readRDS(sprintf("%s/functions/spin/schaefer400_sphericalrotations_N10000.rds", wd))

# 2. Within- and between-network connectivity

load(sprintf("%s/sourcedata/fcmats_%s.rdata", wd, atlas_name))

source(sprintf("%s/functions/calc_node_connectivity.R", wd))

network_label <- atlas$network_label

wnc_nodes <- calc_node_connectivity(
  mats = mats,
  network_label = network_label,
  type = "WNC"
)

bnc_nodes <- calc_node_connectivity(
  mats = mats,
  network_label = network_label,
  type = "BNC"
)

# 3. Group-level hierarchical alignment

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

plot_brain_corr <- function(data, fc_type = NULL, min, max, rho, pspin, state = NULL) {
  pspin_lab <- ifelse(round(pspin, 4) == 0, "< 0.0001", paste0("= ", sprintf("%.4f", pspin)))
  title_scatter <- paste0("rho = ", sprintf("%.2f", rho), "; Pspin ", pspin_lab)
  p_brain <- ggplot() + geom_brain(data = data, mapping = aes(fill = value),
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
    paletteer::scale_color_paletteer_c("grDevices::RdYlBu", limits = c(min, max), direction = 1, na.value = NA) +
    paletteer::scale_fill_paletteer_c("grDevices::RdYlBu", limits = c(min, max), direction = 1, na.value = NA) +
    geom_smooth(method = "lm", se = TRUE, col = "black", linewidth = 0.35) +
    labs(x = "S-A Axis Rank", y = fc_type, title = title_scatter) +
    coord_cartesian(ylim = c(min, max)) +
    theme_classic(base_size = 8) +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5, size = 8))
  free(p_brain) / free(p_corr)
}

wnc_hc <- compute_state_mean(wnc_nodes, "HC")
wnc_doc <- compute_state_mean(wnc_nodes, "DoC")
wnc_awake <- compute_state_mean(wnc_nodes, "Awake")
wnc_deep <- compute_state_mean(wnc_nodes, "Deep")
wnc_wake <- compute_state_mean(wnc_nodes, "Wake")
wnc_n2 <- compute_state_mean(wnc_nodes, "N2")

# Pathological LOC
min_wnc_patho <- min(wnc_hc$mdata, wnc_doc$mdata)
max_wnc_patho <- max(wnc_hc$mdata, wnc_doc$mdata)
p_wnc_hc <- plot_brain_corr(wnc_hc$result, "Within-network FC",
  min_wnc_patho, max_wnc_patho,
  wnc_hc$rho, wnc_hc$pspin, "HC")
p_wnc_doc <- plot_brain_corr(wnc_doc$result, "Within-network FC",
  min_wnc_patho, max_wnc_patho,
  wnc_doc$rho, wnc_doc$pspin, "DoC")

# Pharmacological LOC
min_wnc_pharm <- min(wnc_awake$mdata, wnc_deep$mdata)
max_wnc_pharm <- max(wnc_awake$mdata, wnc_deep$mdata)
p_wnc_awake <- plot_brain_corr(wnc_awake$result, "Within-network FC",
  min_wnc_pharm, max_wnc_pharm,
  wnc_awake$rho, wnc_awake$pspin, "Awake")
p_wnc_deep <- plot_brain_corr(wnc_deep$result, "Within-network FC",
  min_wnc_pharm, max_wnc_pharm,
  wnc_deep$rho, wnc_deep$pspin, "Deep")

# Physiological LOC
min_wnc_physi <- min(wnc_wake$mdata, wnc_n2$mdata)
max_wnc_physi <- max(wnc_wake$mdata, wnc_n2$mdata)
p_wnc_wake <- plot_brain_corr(wnc_wake$result, "Within-network FC",
  min_wnc_physi, max_wnc_physi,
  wnc_wake$rho, wnc_wake$pspin, "Wake")
p_wnc_n2 <- plot_brain_corr(wnc_n2$result, "Within-network FC",
  min_wnc_physi, max_wnc_physi,
  wnc_n2$rho, wnc_n2$pspin, "N2")

ggsave(sprintf("%s/cp_mwnc-hc.pdf", out_dir), p_wnc_hc, width = 6, height = 6, units = "cm")
ggsave(sprintf("%s/cp_mwnc-doc.pdf", out_dir), p_wnc_doc, width = 6, height = 6, units = "cm")
ggsave(sprintf("%s/cp_mwnc-awake.pdf", out_dir), p_wnc_awake, width = 6, height = 6, units = "cm")
ggsave(sprintf("%s/cp_mwnc-deep.pdf", out_dir), p_wnc_deep, width = 6, height = 6, units = "cm")
ggsave(sprintf("%s/cp_mwnc-wake.pdf", out_dir), p_wnc_wake, width = 6, height = 6, units = "cm")
ggsave(sprintf("%s/cp_mwnc-n2.pdf", out_dir), p_wnc_n2, width = 6, height = 6, units = "cm")

bnc_hc <- compute_state_mean(bnc_nodes, "HC")
bnc_doc <- compute_state_mean(bnc_nodes, "DoC")
bnc_awake <- compute_state_mean(bnc_nodes, "Awake")
bnc_deep <- compute_state_mean(bnc_nodes, "Deep")
bnc_wake <- compute_state_mean(bnc_nodes, "Wake")
bnc_n2 <- compute_state_mean(bnc_nodes, "N2")

# Pathological LOC
min_bnc_patho <- min(bnc_hc$mdata, bnc_doc$mdata)
max_bnc_patho <- max(bnc_hc$mdata, bnc_doc$mdata)
p_bnc_hc <- plot_brain_corr(bnc_hc$result, "Between-network FC",
  min_bnc_patho, max_bnc_patho,
  bnc_hc$rho, bnc_hc$pspin, "HC")
p_bnc_doc <- plot_brain_corr(bnc_doc$result, "Between-network FC",
  min_bnc_patho, max_bnc_patho,
  bnc_doc$rho, bnc_doc$pspin, "DoC")

# Pharmacological LOC
min_bnc_pharm <- min(bnc_awake$mdata, bnc_deep$mdata)
max_bnc_pharm <- max(bnc_awake$mdata, bnc_deep$mdata)
p_bnc_awake <- plot_brain_corr(bnc_awake$result, "Between-network FC",
  min_bnc_pharm, max_bnc_pharm,
  bnc_awake$rho, bnc_awake$pspin, "Awake")
p_bnc_deep <- plot_brain_corr(bnc_deep$result, "Between-network FC",
  min_bnc_pharm, max_bnc_pharm,
  bnc_deep$rho, bnc_deep$pspin, "Deep")

# Physiological LOC
min_bnc_physi <- min(bnc_wake$mdata, bnc_n2$mdata)
max_bnc_physi <- max(bnc_wake$mdata, bnc_n2$mdata)
p_bnc_wake <- plot_brain_corr(bnc_wake$result, "Between-network FC",
  min_bnc_physi, max_bnc_physi,
  bnc_wake$rho, bnc_wake$pspin, "Wake")
p_bnc_n2 <- plot_brain_corr(bnc_n2$result, "Between-network FC",
  min_bnc_physi, max_bnc_physi,
  bnc_n2$rho, bnc_n2$pspin, "N2")

ggsave(sprintf("%s/cp_mbnc-hc.pdf", out_dir), p_bnc_hc, width = 6, height = 6, units = "cm")
ggsave(sprintf("%s/cp_mbnc-doc.pdf", out_dir), p_bnc_doc, width = 6, height = 6, units = "cm")
ggsave(sprintf("%s/cp_mbnc-awake.pdf", out_dir), p_bnc_awake, width = 6, height = 6, units = "cm")
ggsave(sprintf("%s/cp_mbnc-deep.pdf", out_dir), p_bnc_deep, width = 6, height = 6, units = "cm")
ggsave(sprintf("%s/cp_mbnc-wake.pdf", out_dir), p_bnc_wake, width = 6, height = 6, units = "cm")
ggsave(sprintf("%s/cp_mbnc-n2.pdf", out_dir), p_bnc_n2, width = 6, height = 6, units = "cm")

# Source data
wnc_mdata <- data.frame(
  region = atlas$label_7network,
  sarank = sarank,
  HC = wnc_hc$mdata,
  DoC = wnc_doc$mdata,
  Awake = wnc_awake$mdata,
  Deep = wnc_deep$mdata,
  Wake = wnc_wake$mdata,
  N2 = wnc_n2$mdata
)
bnc_mdata <- data.frame(
  region = atlas$label_7network,
  sarank = sarank,
  HC = bnc_hc$mdata,
  DoC = bnc_doc$mdata,
  Awake = bnc_awake$mdata,
  Deep = bnc_deep$mdata,
  Wake = bnc_wake$mdata,
  N2 = bnc_n2$mdata
)
write.csv(wnc_mdata, sprintf("%s/sd_400wnc.csv", out_dir), row.names = FALSE)
write.csv(bnc_mdata, sprintf("%s/sd_400bnc.csv", out_dir), row.names = FALSE)

states <- c("HC", "DoC", "Awake", "Deep", "Wake", "N2")
state_colors <- c("HC" = "#6A3D9A", "DoC" = "#CAB2D6",
  "Deep" = "#B2DF8A", "Awake" = "#33A02C",
  "Wake" = "#FF7F00", "N2" = "#FDBF6F")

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

wnc_stats <- create_stats_summary(
  HC = wnc_hc,
  DoC = wnc_doc,
  Awake = wnc_awake,
  Deep = wnc_deep,
  Wake = wnc_wake,
  N2 = wnc_n2
)

wnc_stats$type <- "Within-network"
bnc_stats <- create_stats_summary(
  HC = bnc_hc,
  DoC = bnc_doc,
  Awake = bnc_awake,
  Deep = bnc_deep,
  Wake = bnc_wake,
  N2 = bnc_n2
)
bnc_stats$type <- "Between-network"

net_stats <- rbind(wnc_stats, bnc_stats)
net_stats

write.csv(net_stats,
  file = sprintf("%s/stats_state-mean.csv", out_dir),
  row.names = FALSE)

# 4. Individual-level hierarchical alignment

rhos <- sapply(wnc_nodes, function(x) cor(x, sarank, method = "spearman"))
wn_alignment <- data.frame(rho = rhos,
  subj = sub(".*_", "", names(rhos)),
  state = sub("_.*", "", names(rhos)))

rhos <- sapply(bnc_nodes, function(x) cor(x, sarank, method = "spearman"))
bn_alignment <- data.frame(rho = rhos,
  subj = sub(".*_", "", names(rhos)),
  state = sub("_.*", "", names(rhos)))

net_alignment <- data.frame(
  subj = wn_alignment$subj,
  state = wn_alignment$state,
  wn = wn_alignment$rho,
  bn = bn_alignment$rho
)
write.csv(net_alignment,
  file = sprintf("%s/sd_ind-net-alignment.csv", out_dir),
  row.names = FALSE)

source(sprintf("%s/functions/plot_box.R", wd))

minvalue <- min(wn_alignment$rho)
maxvalue <- max(wn_alignment$rho)

p_wnc_patho <- plot_box(wn_alignment, c("HC", "DoC"), value = "rho", paired = FALSE,
  ylow = -0.4, yhigh = 0.2, ybreak = 0.2,
  minvalue = minvalue, maxvalue = maxvalue)
p_wnc_pharm <- plot_box(wn_alignment, c("Awake", "Deep"), value = "rho", paired = TRUE,
  ylow = -0.4, yhigh = 0.2, ybreak = 0.2,
  minvalue = minvalue, maxvalue = maxvalue)
p_wnc_physi <- plot_box(wn_alignment, c("Wake", "N2"), value = "rho", paired = TRUE,
  ylow = -0.4, yhigh = 0.2, ybreak = 0.2,
  minvalue = minvalue, maxvalue = maxvalue)

minvalue <- min(bn_alignment$rho)
maxvalue <- max(bn_alignment$rho)

p_bnc_patho <- plot_box(bn_alignment, c("HC", "DoC"), value = "rho", paired = FALSE,
  ylow = -0.4, yhigh = 0.4, ybreak = 0.2,
  minvalue = minvalue, maxvalue = maxvalue)
p_bnc_pharm <- plot_box(bn_alignment, c("Awake", "Deep"), value = "rho", paired = TRUE,
  ylow = -0.4, yhigh = 0.4, ybreak = 0.2,
  minvalue = minvalue, maxvalue = maxvalue)
p_bnc_physi <- plot_box(bn_alignment, c("Wake", "N2"), value = "rho", paired = TRUE,
  ylow = -0.4, yhigh = 0.4, ybreak = 0.2,
  minvalue = minvalue, maxvalue = maxvalue)

p_wnc_all_hor <- p_wnc_patho | p_wnc_pharm | p_wnc_physi
p_bnc_all_hor <- p_bnc_patho | p_bnc_pharm | p_bnc_physi

p_all <- p_wnc_all_hor / p_bnc_all_hor
p_all
ggsave(sprintf("%s/box_alignment-all.pdf", out_dir),
  plot = p_all, width = 8, height = 9, units = "cm")

source(sprintf("%s/functions/compute_comparison_stats.R", wd))

stats_patho <- compute_comparison_stats(wn_alignment, c("HC", "DoC"), value = "rho", paired = FALSE)
stats_pharm <- compute_comparison_stats(wn_alignment, c("Awake", "Deep"), value = "rho", paired = TRUE)
stats_physi <- compute_comparison_stats(wn_alignment, c("Wake", "N2"), value = "rho", paired = TRUE)
stats_wn <- bind_rows(stats_patho, stats_pharm, stats_physi)
stats_wn$type <- "wn"

stats_patho <- compute_comparison_stats(bn_alignment, c("HC", "DoC"), value = "rho", paired = FALSE)
stats_pharm <- compute_comparison_stats(bn_alignment, c("Awake", "Deep"), value = "rho", paired = TRUE)
stats_physi <- compute_comparison_stats(bn_alignment, c("Wake", "N2"), value = "rho", paired = TRUE)
stats_bn <- bind_rows(stats_patho, stats_pharm, stats_physi)
stats_bn$type <- "bn"

stats_table <- rbind(stats_wn, stats_bn)
stats_table
write.csv(stats_table, sprintf("%s/stats_ind-alignment.csv", out_dir), row.names = FALSE)
