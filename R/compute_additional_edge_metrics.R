library(terra)
library(igraph)

source("R/point_pairs_as_lines.R")

# We will measure the size of the Largest Connected Component (LCC)
.test_edge_effect <- function(from_node, to_node, base_graph) {

  # add edge to graph
  temp_g <- add_edges(base_graph, c(from_node, to_node))
  
  # get llc
  components <- components(temp_g)
  mean_comp_size <- mean(components$csize)
  
  # Calculate Edge Density as well
  #dens <- edge_density(temp_g)
  
  return(data.frame(mcc_size = mean_comp_size))
}



compute_additional_edge_metrics <- function (x, dist) {
  
  d <- terra::distance(x, pairs = T)
  
  accepted <- d[d[,3] <= dist, 1:2] |> as.data.frame()
  rejected <- d[d[,3] > dist,] |> as.data.frame()
  
  g <- graph_from_data_frame(d = accepted,
                             directed = FALSE,
                             vertices = data.frame(name = seq_len(nrow(x))))
  
  scores <- do.call(rbind, lapply(1:nrow(rejected), function(i) {
    row <- rejected[i, ]
    effect <- .test_edge_effect(row$from, row$to, g)

    data.frame(
      id_1 = row$from,
      id_2 = row$to,
      distance = row$value,
      new_mcc_size = effect$mcc_size
    )
  }))
  
  scores <- scores[order(-scores$new_mcc_size, scores$distance), ]
  scores$efficiency <- scores$new_mcc_size / scores$distance
  
  edges <- point_pairs_as_lines(v, scores[,1:2])
  values(edges) <- scores
  
  return (edges)
}