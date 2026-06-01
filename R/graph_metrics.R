source("R/calc_effective_resistance.R")




pairwise_mean_effective_resistance <- function(component) {
  # add simple weights if edges are unweighted
  if(is.null(E(component)$weight)){
    E(component)$weight <- 1
  }
  # prepare graph and all pointpairs in graph
  cholL <- .graph_to_laplacian(component)
  pairs <- utils::combn(V(component), 2) |> t()
  
  result <- compute_resistance_matrix(cholL, pairs)
  
  mean(result)
}

components_pairwise_mean_effective_resistance <- function(graph) {
  clu <- igraph::components(graph)
  
  res <- base::lapply(base::seq_len(clu$no), function(i) {
    comp <- igraph::induced_subgraph(graph, which(clu$membership == i))
    if(base::length(igraph::V(comp)) > 2) {
      r <- pairwise_mean_effective_resistance(comp)
    } else {
      r <- 0
    }
    r
  })
  res <- do.call(rbind, res)
  return(res)
}



delta_pairwise_mean_effective_resistance <- function(graph, baseline) {
  stopifnot(igraph::components(graph)$no == length(baseline))
  
  if (length(baseline) < 2){
    res <- pairwise_mean_effective_resistance(graph)
  } else {
    res <- components_pairwise_mean_effective_resistance(graph)
  }
  
  (res - baseline) / baseline * 100 |> as.integer()
}

component_index <- function(graph) {
  n <- length(igraph::V(g))
  sizes <- igraph::components(graph)$csize
  index <- sizes * sizes / (n^2)
  sum(index)
}

delta_component_index <- function(graph, baseline, n_baseline = Inf) {
  if (igraph::components(graph)$no < n_baseline) {
    delta <- (component_index(graph) - baseline) / baseline
  } else {
    delta <- -1
  }
  return(delta)
}

candidate_component_index <- function(graph, candidate_edges) {
  baseline <- component_index(graph)
  n_baseline <- igraph::components(graph)$no
  result <- lapply(seq_len(nrow(candidate_edges)), function(i) {
    candidate_edge <- candidate_edges[i,]
    candidate_graph <- igraph::add_edges(graph, candidate_edge)
    delta_component_index(candidate_graph,
                          baseline, 
                          n_baseline)
  })
  do.call(rbind, result)
}


# ------------------------------------------------------------------------------
# old(er) metrics
# ------------------------------------------------------------------------------


algebraic_connectivity <- function(graph) {
  # add simple weights if edges are unweighted
  if(is.null(E(graph)$weight)){
    E(graph)$weight <- 1
  }
  
  #get laplacian matrix
  L <- igraph::laplacian_matrix(graph, weight = E(graph)$weight, normalization = "unnormalized")
  
  # compute eigenvalues
  eigenvalues <- base::eigen(as.matrix(L), symmetric = TRUE, only.values = TRUE)$values
  
  # sort ascending and return second smallest
  eigenvalues <- base::sort(eigenvalues)
  
  return(eigenvalues[2])
}

components_algebraic_connectivity <- function(graph) {
  clu <- igraph::components(graph)
  
  res <- base::lapply(base::seq_len(clu$no), function(i) {
    comp <- igraph::induced_subgraph(g, which(clu$membership == i))
    if(base::length(igraph::V(comp)) > 2) {
      r <- algebraic_connectivity(comp)
    } else {
      r <- 0
    }
    r
  })
  res <- do.call(rbind, res)
  return(res)
}

delta_algebraic_connectivity <- function(graph, baseline) {
  stopifnot(igraph::components(graph)$no == length(baseline))
  
  if (length(baseline) < 2){
    res <- algebraic_connectivity(graph)
  } else {
    res <- components_algebraic_connectivity(graph)
  }
  
  (res - baseline) / baseline * 100 |> as.integer()
}

