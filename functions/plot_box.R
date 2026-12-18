plot_box <- function(data, state_pair, value, paired = FALSE,
                     ylow = NULL, yhigh = NULL, ybreak = NULL,
                     minvalue = NULL, maxvalue = NULL,
                     y_title = NULL, x_title = NULL, title = NULL) {
  
  data_subset <- subset(data, data$state %in% state_pair)
  data_subset$state <- factor(data_subset$state, levels = state_pair)
  
  wide_data <- data_subset %>%
    tidyr::pivot_wider(id_cols = subj, names_from = state, values_from = all_of(value))
  
  tt <- t.test(wide_data[[state_pair[2]]], wide_data[[state_pair[1]]], paired = paired)
  
  p_label <- dplyr::case_when(
    tt$p.value < 0.001 ~ "***",
    tt$p.value < 0.01  ~ "**",
    tt$p.value < 0.05  ~ "*",
    TRUE               ~ ""
  )
  
  state_colors <- c(
    "HC"    = "#6A3D9A",
    "DoC"   = "#CAB2D6",
    "Deep"  = "#B2DF8A",
    "Awake" = "#33A02C",
    "Wake"  = "#FF7F00",
    "N2"    = "#FDBF6F"
  )
  state_colors_selected <- state_colors[state_pair]
  
  offset <- 0.2
  
  p <- ggplot(data_subset,
              aes(x = state, y = .data[[value]], fill = state, color = state)) +
    geom_boxplot(color = "black", alpha = 1, width = 0.2,
                 outlier.shape = NA,
                 position = position_nudge(x = -offset)) +
    geom_point(aes(color = state), size = 1, alpha = 1,
               position = position_nudge(x = offset)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.5 /.pt)
  
  if (paired) {
    p <- p + geom_line(
      aes(group = subj),
      color = "gray60",
      linetype = "solid",
      linewidth = 0.5 /.pt,
      alpha = 0.3,
      position = position_nudge(x = offset)
    )
  }
  
  p <- p +
    labs(x = x_title, y = y_title, title = NULL) +
    scale_fill_manual(values = state_colors_selected) +
    scale_color_manual(values = state_colors_selected) +
    scale_x_discrete(limits = state_pair) +
    scale_y_continuous(
      breaks = seq(ylow, yhigh, by = ybreak),
      labels = scales::number_format(accuracy = 0.1)
    ) +
    theme_classic(base_size = 8) +
    annotate("text",
             x = 1.5,
             y = maxvalue,
             label = p_label,
             size = 10 / .pt) +
    theme(
      legend.position = "none",
      axis.text = element_text(size = 8,colour = "black"),
      plot.title = element_text(hjust = 0.5, size = 8),
      axis.text.x = element_text(angle = 0, hjust = 0.5, margin = margin(t = 4)),
      axis.title.y = element_text(margin = margin(r = 4)),
      plot.margin = margin(b = 10)
    )
  
  if (!is.null(minvalue) | !is.null(maxvalue)) {
    p <- p + coord_cartesian(ylim = c(minvalue, maxvalue))
  }
  
  return(p)
}