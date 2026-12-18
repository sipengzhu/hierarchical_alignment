library(ggplot2)
library(dplyr)
library(tidyr)
library(purrr)
library(patchwork)
library(lme4)
library(lmerTest)

options(stringsAsFactors = FALSE)

# 1. Configuration

wd <- getwd()
out_dir <- sprintf("%s/s2_coupling", wd)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
atlas_name <- "Schaefer400"

state_levels <- c("HC", "DoC", "Awake", "Deep", "Wake", "N2")

state_colors <- c(
  "HC" = "#6A3D9A",
  "DoC" = "#CAB2D6",
  "Deep" = "#B2DF8A",
  "Awake" = "#33A02C",
  "Wake" = "#FF7F00",
  "N2" = "#FDBF6F"
)

# 2. Hierarchical alignment

atlas <- read.csv(sprintf("%s/sourcedata/%s.csv", wd, atlas_name), row.names = 1)
sarank <- atlas$sa_rank

load(file.path(wd, "sourcedata", paste0("fcmats_", atlas_name, ".rdata")))

fcs <- as.data.frame(
  sapply(mats, function(mat) rowMeans(mat))
)

alignment <- vapply(
  fcs,
  function(x) cor(x, sarank, method = "spearman"),
  numeric(1)
)

alignment_mean <- mean(alignment, na.rm = TRUE)
alignment_sd <- sd(alignment, na.rm = TRUE)

stopifnot(
  is.finite(alignment_sd),
  alignment_sd > 0
)

alignment_z <- (alignment - alignment_mean) / alignment_sd

# 3. Data preparation

prepare_analysis_data <- function(dat, sample_ids) {

  missing_ids <- setdiff(sample_ids, rownames(dat))

  if (length(missing_ids) > 0) {
    stop(
      "Missing samples: ",
      paste(missing_ids, collapse = ", ")
    )
  }

  dat <- dat[sample_ids, , drop = FALSE]

  sample_names <- rownames(dat)

  state <- sub("_.*", "", sample_names)
  raw_id <- sub("^[^_]+_", "", sample_names)

  dataset <- dplyr::case_when(
    state %in% c("HC", "DoC") ~ "Pathological",
    state %in% c("Awake", "Deep") ~ "Pharmacological",
    state %in% c("Wake", "N2") ~ "Physiological",
    TRUE ~ NA_character_
  )

  if (anyNA(dataset)) {
    stop("Unrecognized state labels in sample names.")
  }

  consciousness <- ifelse(
    state %in% c("HC", "Awake", "Wake"),
    "Conscious",
    "Unconscious"
  )

  subject_id <- ifelse(
    dataset == "Pathological",
    paste(dataset, state, raw_id, sep = "_"),
    paste(dataset, raw_id, sep = "_")
  )

  dat$alignment <- unname(alignment[sample_names])
  dat$alignment_z <- unname(alignment_z[sample_names])

  dat$state <- factor(state, levels = state_levels)

  dat$consciousness <- factor(
    consciousness,
    levels = c("Conscious", "Unconscious")
  )

  dat$dataset <- factor(
    dataset,
    levels = c(
      "Pathological",
      "Pharmacological",
      "Physiological"
    )
  )

  dat$subject_id <- factor(subject_id)

  dat
}

# 4. Descriptive Spearman correlations

summarise_spearman <- function(dat, metrics) {

  dat %>%
    select(consciousness, alignment, all_of(metrics)) %>%
    pivot_longer(
      cols = all_of(metrics),
      names_to = "metric",
      values_to = "value"
    ) %>%
    group_by(consciousness, metric) %>%
    summarise(
      ct = list(
        psych::corr.test(
          value,
          alignment,
          method = "spearman"
        )
      ),
      .groups = "drop"
    ) %>%
    mutate(
      rho = map_dbl(ct, ~ as.numeric(.x$r)),
      ci_lower = map_dbl(ct, ~ as.numeric(.x$ci[, "lower"])),
      ci_upper = map_dbl(ct, ~ as.numeric(.x$ci[, "upper"])),
      pval = map_dbl(ct, ~ as.numeric(.x$p))
    ) %>%
    mutate(
      rho = round(rho, 2),
      ci_lower = round(ci_lower, 2),
      ci_upper = round(ci_upper, 2),
      p_formatted = ifelse(
        pval < 0.0001,
        "< 0.0001",
        sprintf("%.4f", pval)
      ),
      ci_95 = sprintf(
        "[%.2f, %.2f]",
        ci_lower,
        ci_upper
      )
    ) %>%
    select(-ct) %>%
    as.data.frame()
}

# 5. Linear mixed-effects models

run_consciousness_interaction <- function(dat, metric) {

  dat$value <- dat[[metric]]

  dat <- dat %>%
    filter(
      complete.cases(
        value,
        alignment_z,
        consciousness,
        dataset,
        subject_id
      )
    ) %>%
    droplevels()

  fit <- lmerTest::lmer(
    value ~ alignment_z * consciousness +
      dataset * consciousness +
      (1 | subject_id),
    data = dat,
    REML = TRUE
  )

  coef_tab <- coef(
    summary(fit, ddf = "Satterthwaite")
  )

  term <- "alignment_z:consciousnessUnconscious"

  if (!term %in% rownames(coef_tab)) {
    stop("Interaction term not found: ", term)
  }

  beta <- coef_tab[term, "Estimate"]
  se <- coef_tab[term, "Std. Error"]
  df <- coef_tab[term, "df"]
  tval <- coef_tab[term, "t value"]
  pval <- coef_tab[term, "Pr(>|t|)"]

  tcrit <- qt(0.975, df)

  data.frame(
    metric = metric,
    N = nrow(dat),
    N_subject = n_distinct(dat$subject_id),
    beta = beta,
    SE = se,
    df = df,
    t = tval,
    CI.low = beta - tcrit * se,
    CI.high = beta + tcrit * se,
    P = pval,
    singular = lme4::isSingular(fit)
  )
}

# 6. Visualization

plot_corr <- function(data, metric, xlab, interaction_results) {

  plot_data <- data %>%
    filter(
      complete.cases(
        .data[[metric]],
        alignment,
        consciousness,
        state
      )
    )

  stats_corr <- plot_data %>%
    group_by(consciousness) %>%
    summarise(
      rho = cor(
        .data[[metric]],
        alignment,
        method = "spearman"
      ),
      pval = cor.test(
        .data[[metric]],
        alignment,
        method = "spearman",
        exact = FALSE
      )$p.value,
      .groups = "drop"
    )

  interaction_p <- interaction_results$P[
    interaction_results$metric == metric
  ]

  if (length(interaction_p) != 1L) {
    stop("Expected one interaction P-value for: ", metric)
  }

  format_p <- function(p) {
    if (p < 0.001) {
      "< 0.001"
    } else {
      sprintf("= %.3f", p)
    }
  }

  title_text <- paste(
    c(
      sprintf(
        "%s: rho = %.2f, P %s",
        stats_corr$consciousness[1],
        stats_corr$rho[1],
        format_p(stats_corr$pval[1])
      ),
      sprintf(
        "%s: rho = %.2f, P %s",
        stats_corr$consciousness[2],
        stats_corr$rho[2],
        format_p(stats_corr$pval[2])
      ),
      paste0("Interaction: P ", format_p(interaction_p))
    ),
    collapse = "\n"
  )

  ggplot(
    plot_data,
    aes(
      x = .data[[metric]],
      y = alignment
    )
  ) +
    geom_point(
      aes(
        fill = state,
        shape = state
      ),
      size = 1.5,
      color = "black"
    ) +
    geom_smooth(
      aes(group = consciousness),
      method = "lm",
      se = TRUE,
      color = "black",
      fill = "grey30",
      alpha = 0.3,
      linewidth = 0.35,
      show.legend = FALSE
    ) +
    scale_fill_manual(values = state_colors) +
    scale_shape_manual(
      values = c(
        HC = 21,
        DoC = 24,
        Awake = 21,
        Deep = 24,
        Wake = 21,
        N2 = 24
      )
    ) +
    labs(
      title = title_text,
      x = xlab,
      y = "Hierarchical Alignment",
      fill = "State",
      shape = "State"
    ) +
    theme_classic(base_size = 8) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 8
      ),
      axis.text = element_text(size = 8),
      legend.position = "right",
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 8),
      axis.title.x = element_text(
        margin = margin(t = 4)
      ),
      axis.title.y = element_text(
        margin = margin(r = 6)
      )
    )
}

# 7. Topological analysis

topo <- read.csv(sprintf("%s/sourcedata/topo.csv", wd), row.names = 1)

topo_metrics <- colnames(topo)

topo <- prepare_analysis_data(
  topo,
  sample_ids = names(mats)
)

stats_topo <- summarise_spearman(
  topo,
  topo_metrics
)

stats_topo

write.csv(
  stats_topo,
  file.path(out_dir, "stats_topo.csv"),
  row.names = FALSE
)

interaction_topo <- map_dfr(
  topo_metrics,
  ~ run_consciousness_interaction(topo, .x)
)

print(interaction_topo)

write.csv(
  interaction_topo,
  file.path(
    out_dir,
    "stats_topo_interaction_LMM.csv"
  ),
  row.names = FALSE
)

p_mipl <- plot_corr(
  data = topo,
  metric = "mipl",
  xlab = "Functional Integration",
  interaction_results = interaction_topo
)

p_mcc <- plot_corr(
  data = topo,
  metric = "mcc",
  xlab = "Functional Segregation",
  interaction_results = interaction_topo
)

p_topo <- p_mipl | p_mcc
p_topo

ggsave(
  file.path(out_dir, "corr_topo.pdf"),
  plot = p_topo,
  width = 16,
  height = 14,
  units = "cm"
)

# 8. Cognitive matching analysis

cog <- read.csv(sprintf("%s/sourcedata/cog.csv", wd), row.names = 1)

cog_metrics <- colnames(cog)

cog <- prepare_analysis_data(
  cog,
  sample_ids = names(mats)
)

stats_cog <- summarise_spearman(
  cog,
  cog_metrics
)
stats_cog

write.csv(
  stats_cog,
  file.path(out_dir, "stats_cog.csv"),
  row.names = FALSE
)

interaction_cog <- map_dfr(
  cog_metrics,
  ~ run_consciousness_interaction(cog, .x)
)

print(interaction_cog)

write.csv(
  interaction_cog,
  file.path(out_dir, "stats_cog_interaction_LMM.csv"),
  row.names = FALSE
)

p_top <- plot_corr(
  data = cog,
  metric = "TopCorr",
  xlab = "Cognitive Matching Index",
  interaction_results = interaction_cog
)

p_avg <- plot_corr(
  data = cog,
  metric = "AvgCorr",
  xlab = "Cognitive Matching Index",
  interaction_results = interaction_cog
)

p_cog <- p_top | p_avg
p_cog

ggsave(
  file.path(out_dir, "corr_cog.pdf"),
  plot = p_cog,
  width = 16,
  height = 7,
  units = "cm"
)
