compute_network_fc <- function(mats,node_to_net) {
  nets <- unique(node_to_net)

  net_indices <- lapply(nets, function(net) which(node_to_net == net))
  names(net_indices) <- nets
  
  n_nets <- length(nets)
  pairs <- expand.grid(i = 1:n_nets, j = 1:n_nets)
  pairs <- pairs[pairs$i <= pairs$j, ]
  pairs$pair_name <- paste(nets[pairs$i], nets[pairs$j], sep = "_")
  
  result_list <- lapply(mats, function(mat) {
    sub_mat <- as.matrix(mat)
    
    sapply(1:nrow(pairs), function(k) {
      i <- pairs$i[k]
      j <- pairs$j[k]
      
      nodes_i <- net_indices[[i]]
      nodes_j <- net_indices[[j]]
      
      if (i == j) {
        # within
        if (length(nodes_i) > 1) {
          sub_net <- sub_mat[nodes_i, nodes_i]
          return(mean(sub_net[lower.tri(sub_net)], na.rm = TRUE))
        } else {
          return(NA)
        }
      } else {
        # between
        sub_net <- sub_mat[nodes_i, nodes_j]
        return(mean(sub_net, na.rm = TRUE))
      }
    })
  })
  
  result_df <- do.call(cbind, result_list)
  colnames(result_df) <- names(mats)
  rownames(result_df) <- pairs$pair_name
  
  return(as.data.frame(result_df))
}
