calc_node_connectivity <- function(mats, network_label, type = c("WNC", "BNC")) {
  
    type <- match.arg(type)

    same_net <- outer(network_label, network_label, "==")

    if (type == "WNC") {
      mask <- same_net          
    } else {
      mask <- !same_net         
    }

    result <- lapply(names(mats), function(name) {
      mat <- mats[[name]]
      masked_mat <- mat
      masked_mat[!mask] <- NA          
      conn <- rowMeans(masked_mat, na.rm = TRUE)  
      return(conn)
    })

    node.fc <- do.call(cbind, result)
    colnames(node.fc) <- names(mats)

    return(as.data.frame(node.fc))
}