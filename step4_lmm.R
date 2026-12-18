library(ggplot2)
library(ggpubr)
library(pheatmap)
library(tidyverse)
library(patchwork)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(lme4)
library(lmerTest)

options(stringsAsFactors = FALSE)

# 1. Configuration

wd <- getwd()
out_dir <- sprintf("%s/s4_lmm", wd)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

atlas_name <- "Schaefer400"
atlas <- read.csv(sprintf("%s/sourcedata/%s.csv", wd, atlas_name), row.names = 1)
sarank <- atlas$sa_rank

# 2. Hierarchical alignment and network connectivity

load(sprintf("%s/sourcedata/fcmats_%s.rdata", wd, atlas_name))

fcs <- sapply(mats, function(mat) rowMeans(mat))
fcs <- as.data.frame(fcs)
alignment <- sapply(fcs, function(x) cor(x, sarank, method = "spearman"))

source(sprintf("%s/functions/compute_network_fc.R", wd))
nets <- c("DMN", "FPN", "LIM", "VAN", "DAN", "SMN", "VIS")
node_to_net <- atlas$network_label

netfc <- compute_network_fc(
  mats = mats,
  node_to_net = node_to_net
)

metrics <- rownames(netfc)
netfc <- as.data.frame(t(netfc))

fc_matrix <- as.matrix(netfc)
alignment_values <- as.numeric(alignment[rownames(fc_matrix)])

dat <- data.frame(
  sample = rownames(fc_matrix),
  alignment = alignment_values,
  stringsAsFactors = FALSE
)

dat$state <- sub("_.*", "", dat$sample)

dat$state <- factor(
  dat$state,
  levels = c("HC", "DoC", "Awake", "Deep", "Wake", "N2")
)

dat$consciousness <- ifelse(
  dat$state %in% c("HC", "Awake", "Wake"),
  "Conscious",
  "Unconscious"
)

dat$consciousness <- factor(
  dat$consciousness,
  levels = c("Conscious", "Unconscious")
)

dat$dataset <- case_when(
  dat$state %in% c("HC", "DoC") ~ "Pathological",
  dat$state %in% c("Awake", "Deep") ~ "Pharmacological",
  dat$state %in% c("Wake", "N2") ~ "Physiological",
  TRUE ~ NA_character_
)

dat$dataset <- factor(
  dat$dataset,
  levels = c(
    "Pathological",
    "Pharmacological",
    "Physiological"
  )
)

dat$raw_id <- sub("^[^_]+_", "", dat$sample)

dat$subject_id <- ifelse(
  dat$dataset == "Pathological",
  paste(dat$dataset, dat$state, dat$raw_id, sep = "_"),
  paste(dat$dataset, dat$raw_id, sep = "_")
)

dat$subject_id <- factor(dat$subject_id)

# 3. Network-wise linear mixed-effects models

run_fc_lmm <- function(j) {

  dat_j <- dat

  dat_j$fc <- as.numeric(fc_matrix[, j])

  n <- nrow(dat_j)
  n_subject <- n_distinct(dat_j$subject_id)

  empty_result <- data.frame(
    FC = colnames(fc_matrix)[j],
    N = n,
    N_subject = n_subject,
    beta = NA_real_,
    SE = NA_real_,
    df = NA_real_,
    t = NA_real_,
    CI.low = NA_real_,
    CI.high = NA_real_,
    P = NA_real_,
    singular = NA
  )

  dat_j$fc_z <- as.numeric(scale(dat_j$fc))

  dat_j$alignment_z <- as.numeric(
    scale(dat_j$alignment)
  )

  fit <- tryCatch(
    lmerTest::lmer(
      alignment_z ~ fc_z +
        dataset * consciousness +
        (1 | subject_id),
      data = dat_j,
      REML = TRUE
    ),
    error = function(e) {
      warning(
        paste("LMM failed:", colnames(fc_matrix)[j],
          conditionMessage(e))
      )
      NULL
    }
  )

  if (is.null(fit)) {
    return(empty_result)
  }

  coef_tab <- coef(
    summary(fit, ddf = "Satterthwaite")
  )

  beta <- coef_tab["fc_z", "Estimate"]
  se <- coef_tab["fc_z", "Std. Error"]
  df <- coef_tab["fc_z", "df"]
  tval <- coef_tab["fc_z", "t value"]
  pval <- coef_tab["fc_z", "Pr(>|t|)"]

  tcrit <- qt(0.975, df)

  ci_low <- beta - tcrit * se
  ci_high <- beta + tcrit * se

  data.frame(
    FC = colnames(fc_matrix)[j],
    N = n,
    N_subject = n_subject,
    beta = beta,
    SE = se,
    df = df,
    t = tval,
    CI.low = ci_low,
    CI.high = ci_high,
    P = pval,
    singular = lme4::isSingular(fit)
  )
}

lmm_results <- purrr::map_dfr(
  seq_len(ncol(fc_matrix)),
  run_fc_lmm
)

lmm_results$P_FDR <- p.adjust(
  lmm_results$P,
  method = "BH",
  n = nrow(lmm_results)
)

lmm_results$sig <- dplyr::case_when(
  is.na(lmm_results$P_FDR) ~ "",
  lmm_results$P_FDR < 0.001 ~ "***",
  lmm_results$P_FDR < 0.01 ~ "**",
  lmm_results$P_FDR < 0.05 ~ "*",
  TRUE ~ ""
)

write.csv(
  lmm_results,
  sprintf("%s/stats_LMM.csv", out_dir),
  row.names = FALSE
)

# 4. Network-level heatmap

nets <- c("DMN", "FPN", "LIM", "VAN", "DAN", "SMN", "VIS")

net_names <- gsub("VAN", "AMN", nets)

n_net <- length(nets)

beta_mat <- matrix(
  NA_real_,
  nrow = n_net,
  ncol = n_net,
  dimnames = list(net_names, net_names)
)

sig_mat <- matrix(
  "",
  nrow = n_net,
  ncol = n_net,
  dimnames = list(net_names, net_names)
)

for (k in seq_len(nrow(lmm_results))) {

  fc_pair <- strsplit(
    lmm_results$FC[k], "_", fixed = TRUE
  )[[1]]

  stopifnot(length(fc_pair) == 2)

  idx <- match(fc_pair, nets)

  if (anyNA(idx)) {
    stop(paste("Unknown FC label:", lmm_results$FC[k]))
  }

  row_idx <- max(idx)
  col_idx <- min(idx)

  beta_mat[row_idx, col_idx] <- lmm_results$beta[k]
  sig_mat[row_idx, col_idx] <- lmm_results$sig[k]
}

plot_half_heatmap <- function(eff_mat, sig_mat) {

  eff_half <- eff_mat
  sig_half <- sig_mat

  eff_half[upper.tri(eff_half)] <- NA
  sig_half[upper.tri(sig_half)] <- ""

  df_long <- as.data.frame(eff_half) %>%
    tibble::rownames_to_column("row") %>%
    tidyr::pivot_longer(
      cols = -row,
      names_to = "col",
      values_to = "beta"
    ) %>%
    dplyr::mutate(
      row = factor(row, levels = rownames(eff_mat)),
      col = factor(col, levels = colnames(eff_mat)),
      sig = sig_half[
        cbind(
          match(as.character(row), rownames(sig_half)),
          match(as.character(col), colnames(sig_half))
        )
      ]
    ) %>%
    dplyr::filter(!is.na(beta))

  max_abs <- max(
    abs(df_long$beta),
    na.rm = TRUE
  )

  if (!is.finite(max_abs) || max_abs == 0) {
    max_abs <- 1
  }

  p <- ggplot(
    df_long,
    aes(x = col, y = row, fill = beta)
  ) +
    geom_tile(
      color = "black",
      linewidth = 1 / .pt
    ) +
    geom_text(
      aes(label = sig),
      size = 8 / .pt,
      color = "black"
    ) +
    scale_fill_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0,
      limits = c(-max_abs, max_abs),
      name = "Standardized beta"
    ) +
    scale_x_discrete(position = "bottom") +
    scale_y_discrete(
      limits = rev(levels(df_long$row))
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        size = 8,
        vjust = 1
      ),
      axis.text.y = element_text(size = 8),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      legend.position = "right",
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 8)
    ) +
    coord_fixed(ratio = 1)

  return(p)
}

p_heatmap <- plot_half_heatmap(beta_mat, sig_mat)

print(p_heatmap)

ggsave(
  sprintf("%s/htmp_LMM.pdf", out_dir),
  plot = p_heatmap,
  width = 8.5,
  height = 5.5,
  units = "cm"
)

# 5. DMN-AMN connectivity

state_colors <- c(
  HC = "#6A3D9A", DoC = "#CAB2D6",
  Awake = "#33A02C", Deep = "#B2DF8A",
  Wake = "#FF7F00", N2 = "#FDBF6F"
)

fc_data <- data.frame(
  subj = sub(".*_", "", rownames(netfc)),
  state = sub("_.*", "", rownames(netfc)),
  fc = netfc$VAN_DMN
)

source(sprintf("%s/functions/compute_comparison_stats.R", wd))
source(sprintf("%s/functions/plot_box.R", wd))

minvalue <- min(fc_data$fc)
maxvalue <- max(fc_data$fc)

p_patho <- plot_box(fc_data, c("HC", "DoC"), value = "fc", paired = FALSE,
  ylow = -0.3, yhigh = 0.1, ybreak = 0.1,
  minvalue = minvalue, maxvalue = maxvalue)
p_pharm <- plot_box(fc_data, c("Awake", "Deep"), value = "fc", paired = TRUE,
  ylow = -0.3, yhigh = 0.1, ybreak = 0.1,
  minvalue = minvalue, maxvalue = maxvalue)
p_physi <- plot_box(fc_data, c("Wake", "N2"), value = "fc", paired = TRUE,
  ylow = -0.3, yhigh = 0.1, ybreak = 0.1,
  minvalue = minvalue, maxvalue = maxvalue)

p_box_all <- p_patho | p_pharm | p_physi
p_box_all
ggsave(sprintf("%s/box_dmn-van-fc.pdf", out_dir), plot = p_box_all, width = 8, height = 5.5, units = "cm")

stats_patho <- compute_comparison_stats(fc_data, c("HC", "DoC"), value = "fc", paired = FALSE)
stats_pharm <- compute_comparison_stats(fc_data, c("Awake", "Deep"), value = "fc", paired = TRUE)
stats_physi <- compute_comparison_stats(fc_data, c("Wake", "N2"), value = "fc", paired = TRUE)

stats_table <- bind_rows(stats_patho, stats_pharm, stats_physi)
stats_table
write.csv(stats_table, sprintf("%s/stats_dmn-van-fc_t.csv", out_dir), row.names = FALSE)
