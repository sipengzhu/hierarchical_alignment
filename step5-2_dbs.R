library(ggsegSchaefer)
library(ggplot2)
library(ggseg)
library(dplyr)
library(readxl)

options(stringsAsFactors = FALSE)

# 1. Configuration

wd <- getwd()
out_dir <- sprintf("%s/s5_dbs", wd)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

atlas_name <- "Schaefer400"
atlas <- read.csv(sprintf("%s/sourcedata/%s.csv", wd, atlas_name), row.names = 1)
sarank <- atlas$sa_rank

source(sprintf("%s/functions/spin/perm.sphere.p.R", wd))
perm_id_full <- readRDS(sprintf("%s/functions/spin/schaefer400_sphericalrotations_N10000.rds", wd))

# 2. R-map alignment

rmap <- read.csv(sprintf("%s/rmap_schaefer400.csv", out_dir))
rmap <- cbind(rmap, atlas[, c("label_7network", "network_label", "sa_rank")])
rmap$region <- rmap$label_7network

ct <- psych::corr.test(x = rmap$sa_rank, y = rmap$value, method = "spearman")
rho_val <- ct$r
ci_lower <- ct$ci[, "lower"]
ci_upper <- ct$ci[, "upper"]

pspin <- perm.sphere.p(rmap$sa_rank, rmap$value, perm_id_full, corr.type = 'spearman')
pspin_lab <- ifelse(round(pspin, 4) == 0, "< 0.0001", paste0("= ", sprintf("%.4f", pspin)))
title_scatter <- sprintf("rho = %.2f; Pspin %s", rho_val, pspin_lab)
sprintf("rho = %.2f, 95%% CI [%.2f, %.2f], Pspin %s", rho_val, ci_lower, ci_upper, pspin_lab)

p_rmap <- ggplot(rmap, aes(x = sa_rank, y = value)) +
  geom_point(shape = 21, size = 0.2, aes(color = value, fill = value)) +
  scale_fill_gradient2(low = "goldenrod1", mid = "white", high = "#6f1282", midpoint = 0,
    guide = "colourbar", aesthetics = "fill", name = NULL) +
  scale_color_gradient2(low = "goldenrod1", mid = "white", high = "#6f1282", midpoint = 0,
    guide = "colourbar", aesthetics = "color", name = NULL) +
  geom_smooth(method = "lm", se = TRUE, col = "black", linewidth = 0.35) +
  labs(x = "S-A Axis Rank", y = "Spearman rho") +
  annotate(
    "text",
    label = sprintf("rho = %.2f\nPspin %s", rho_val, pspin_lab),
    x = Inf, y = -Inf, hjust = 1.1, vjust = -0.1,
    size = 8 / .pt
  ) +
  theme_classic(base_size = 8) +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5, size = 8))
p_rmap
ggsave(sprintf("%s/corr_sarank_rmap-r.pdf", out_dir), plot = p_rmap, width = 5, height = 5, units = "cm")

# 3. Preoperative hierarchical alignment and clinical improvement

info_dbs <- as.data.frame(read_xlsx(sprintf("%s/sourcedata/info_dbs.xlsx", wd)))
rownames(info_dbs) <- info_dbs$sub

load(sprintf("%s/sourcedata/fcmats_dbs_Schaefer400.rdata", wd))
info <- info_dbs[names(mats), , drop = FALSE]
fcs <- as.data.frame(sapply(mats, function(mat) rowMeans(mat)))
alignment <- sapply(fcs, function(x) cor(x, sarank, method = "spearman"))
info$alignment <- alignment[rownames(info)]

source(sprintf("%s/functions/calc_node_connectivity.R", wd))

bnc_nodes <- calc_node_connectivity(
  mats = mats,
  network_label = atlas$network_label,
  type = "BNC"
)

bn_alignment <- sapply(bnc_nodes, function(x) cor(x, sarank, method = "spearman"))

info$between <- bn_alignment[rownames(info)]

plot_corr <- function(data, var1, var2, seed = 33, x_title = NULL, y_title = NULL) {

  x <- data[[var1]]
  y <- data[[var2]]

  dat_plot <- data.frame(x = x, y = y, id = rownames(data))

  rho_obs <- cor(x, y, method = "spearman")

  n_perm <- 5000
  rho_null <- numeric(n_perm)

  set.seed(seed)
  for (i in seq_len(n_perm)) {
    y_perm <- sample(y)
    rho_null[i] <- cor(x, y_perm, method = "spearman")
  }

  p_perm <- (sum(abs(rho_null) >= abs(rho_obs)) + 1) / (n_perm + 1)

  fmt_p <- function(p) {
    ifelse(round(p, 3) == 0, "< 0.001", paste0("= ", round(p, 3)))
  }

  ggplot(dat_plot, aes(x, y)) +
    geom_smooth(method = "lm", se = TRUE, col = "black", linewidth = 1 / .pt) +
    geom_point(shape = 16, size = 1) +
    annotate(
      "text",
      label = sprintf("rho = %.2f\nPperm %s", rho_obs, fmt_p(p_perm)),
      x = Inf, y = Inf, hjust = 1.1, vjust = 1.1,
      size = 8 / .pt
    ) +
    labs(x = x_title, y = y_title) +
    theme_classic(base_size = 8) +
    theme(axis.text = element_text(size = 8))
}

p_alignment <- plot_corr(
  data = info,
  var1 = "delta_crsr_index",
  var2 = "alignment",
  x_title = "delta CRS-R Index",
  y_title = "Whole-brain\nHierarchical Alignment"
)
p_alignment
ggsave(sprintf("%s/corr_index_alignment.pdf", out_dir), plot = p_alignment, width = 5, height = 4.5, units = "cm")

p_between <- plot_corr(
  data = info,
  var1 = "delta_crsr_index",
  var2 = "between",
  x_title = "delta CRS-R Index",
  y_title = "Between-network\nHierarchical Alignment"
)
p_between
ggsave(sprintf("%s/corr_index_bn-alignment.pdf", out_dir), plot = p_between, width = 5, height = 4.5, units = "cm")

# 4. Leave-one-out sensitivity analysis

loo_sensitivity <- function(data, var1, var2) {

  original_rho <- cor(
    data[[var1]],
    data[[var2]],
    method = "spearman"
  )

  results <- do.call(
    rbind,
    lapply(seq_len(nrow(data)), function(i) {

      d <- data[-i, , drop = FALSE]

      test <- cor.test(
        d[[var1]],
        d[[var2]],
        method = "spearman",
        exact = FALSE
      )

      data.frame(
        excluded_patient = rownames(data)[i],
        rho = unname(test$estimate),
        p_value = test$p.value
      )
    })
  )

  summary <- data.frame(
    original_rho = original_rho,
    rho_min = min(results$rho),
    rho_max = max(results$rho),
    n_significant = sum(results$p_value < 0.05)
  )

  return(summary)
}

loo_alignment <- loo_sensitivity(
  data = info,
  var1 = "alignment",
  var2 = "delta_crsr_index"
)

loo_between <- loo_sensitivity(
  data = info,
  var1 = "between",
  var2 = "delta_crsr_index"
)

loo_summary <- rbind(
  data.frame(
    metric = "Whole-brain",
    loo_alignment
  ),
  data.frame(
    metric = "Between-network",
    loo_between
  )
)

print(loo_summary)

write.csv(
  loo_summary,
  file.path(out_dir, "loo_sensitivity_summary.csv"),
  row.names = FALSE
)

# 5. Nested linear regression

model_data <- data.frame(
  baseline_z = as.numeric(scale(info$baseline_crsr_index)),
  alignment_z = as.numeric(scale(info$alignment)),
  followup_z = as.numeric(scale(info$followup_crsr_index))
)

models <- list(
  Baseline = lm(
    followup_z ~ baseline_z,
    data = model_data
  ),
  Alignment = lm(
    followup_z ~ alignment_z,
    data = model_data
  ),
  Combined = lm(
    followup_z ~ baseline_z + alignment_z,
    data = model_data
  )
)

model_summaries <- lapply(models, summary)

model_fit <- data.frame(
  model = names(models),
  R2 = sapply(model_summaries, function(x) x$r.squared),
  adjusted_R2 = sapply(model_summaries, function(x) x$adj.r.squared),
  row.names = NULL
)

delta_r2 <- model_summaries$Combined$r.squared -
  model_summaries$Baseline$r.squared

model_comparison <- anova(
  models$Baseline,
  models$Combined
)

coef_table <- coef(summary(models$Combined))
ci_table <- confint(models$Combined, level = 0.95)

model_coefficients <- data.frame(
  term = rownames(coef_table),
  beta = coef_table[, "Estimate"],
  SE = coef_table[, "Std. Error"],
  t = coef_table[, "t value"],
  p_value = coef_table[, "Pr(>|t|)"],
  CI_lower = ci_table[, 1],
  CI_upper = ci_table[, 2],
  row.names = NULL
)

print(model_summaries)
print(model_fit)

cat("Delta R-squared:", delta_r2, "\n")

print(model_comparison)
print(model_coefficients)
