compute_comparison_stats <- function(data, state_pair, value, paired = FALSE) {
  
  library(effectsize)
  
  data_subset <- subset(data, data$state %in% state_pair)
  
  wide_data <- data_subset %>%
    pivot_wider(id_cols = subj, names_from = state, values_from = all_of(value))
  
  tt <- t.test(wide_data[[state_pair[2]]], wide_data[[state_pair[1]]], paired = paired)
  
  n2 <- sum(!is.na(wide_data[[state_pair[2]]]))
  
  if (paired) {
    stats_result <- data.frame(
      comparison = paste(state_pair[1], "vs", state_pair[2]),
      delta_M = round(unname(tt$estimate), 2),
      t_value = round(unname(tt$statistic), 2),
      df = round(unname(tt$parameter), 2),
      ci_lower = round(unname(tt$conf.int[1]), 2),
      ci_upper = round(unname(tt$conf.int[2]), 2),
      p_value = round(tt$p.value, 3),
      effect_size = round(unname(tt$statistic) / sqrt(n2), 2),
      effect_type = "Cohen's dz",
      stringsAsFactors = FALSE
    )
  } else {
    hedges_res <- hedges_g(wide_data[[state_pair[2]]], wide_data[[state_pair[1]]], paired = FALSE)
    stats_result <- data.frame(
      comparison = paste(state_pair[1], "vs", state_pair[2]),
      delta_M = round(unname(tt$estimate[1]) - unname(tt$estimate[2]), 2),
      t_value = round(unname(tt$statistic), 2),
      df = round(unname(tt$parameter), 2),
      ci_lower = round(unname(tt$conf.int[1]), 2),
      ci_upper = round(unname(tt$conf.int[2]), 2),
      p_value = round(tt$p.value, 3),
      effect_size = round(hedges_res$Hedges_g, 2),
      effect_type = "Hedges' g",
      stringsAsFactors = FALSE
    )
  }
  
  return(stats_result)
}