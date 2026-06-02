source("R/calc_effective_resistance.R")

.local_connectivity <- function(component) {
  # add simple weights if edges are unweighted
  if (is.null(E(component)$weight)) {
    E(component)$weight <- 1
  }

  # prepare graph and all pointpairs in graph
  cholesky_laplacian <- .graph_to_laplacian(component)
  pairs <- utils::combn(V(component), 2) |> t()

  result <- compute_resistance_matrix(cholesky_laplacian, pairs)
  mean(result)
}

local_connectivity_index <- function(graph) {
  clu <- igraph::components(graph)

  if (clu$no < 2) {
    res <- .local_connectivity(graph)
  } else {
    res <- lapply(seq_len(clu$no), function(i) {
      comp <- igraph::induced_subgraph(graph, which(clu$membership == i))
      if (length(igraph::V(comp)) > 2) {
        r <- .local_connectivity(comp)
      } else {
        r <- 0
      }
      r
    })
    res <- do.call(rbind, res)
  }

  res
}

normalize_by_configuration <- function(candidates, index, field) {
  stopifnot(length(index) == nrow(candidates))
  
  if (inherits(candidates, "SpatVector")){
    candidates <- data.frame(candidates)
  }
  
  candidates$rowid <- seq_len(nrow(candidates))
  candidates <- candidates[c("rowid", field)]
  normal_df <- data.frame(config = unique(candidates[[field]]))

  borders <- sapply(normal_df$config, function(config) {
    min_val <- index[candidates[[field]] == config] |> min()
    max_val <- index[candidates[[field]] == config] |> max()
    return(c(min_val, max_val))
  })
  borders <- t(borders) |> as.data.frame()
  names(borders) <- c("min", "max")
  normal_df <- cbind(normal_df, borders)

  normal_df <- merge(candidates, normal_df,
                     by.x = field, by.y = "config",
                     all.x = T)
  normal_df <- normal_df[order(normal_df$rowid),]
  
  (normal_df$max - index) / (normal_df$max - normal_df$min)
}

candidate_local_conn_index <- function(candidates, weight_matrix, graph) {
  lci <- lapply(seq_len(nrow(candidates)), function(i) {
    candidate_edges <- cbind(weight_matrix[i, ],
                             seq_len(ncol(weight_matrix)),
                             length(V(graph)) + 1) |>
      stats::na.omit()
    weight <- candidate_edges[, 1]
    edges <- c(t(candidate_edges[, 2:3]))
    candidate_graph <- add_vertices(graph, 1)
    candidate_graph <- add_edges(candidate_graph, edges, weight = weight)
    mean(local_connectivity_index(candidate_graph))
  })
  
  unlist(lci)
}

delta_local_connectivity_index <- function(graph, baseline) {
  stopifnot(igraph::components(graph)$no == length(baseline))

  res <- local_connectivity_index(graph)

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
  delta
}

candidate_component_index <- function(graph, candidate_edges) {
  baseline <- component_index(graph)
  n_baseline <- igraph::components(graph)$no
  result <- lapply(seq_len(nrow(candidate_edges)), function(i) {
    candidate_edge <- candidate_edges[i, ]
    candidate_graph <- igraph::add_edges(graph, candidate_edge)
    delta_component_index(
      candidate_graph,
      baseline,
      n_baseline
    )
  })
  do.call(rbind, result)
}


# ------------------------------------------------------------------------------
# old(er) metrics
# ------------------------------------------------------------------------------
algebraic_connectivity <- function(graph) {
  # add simple weights if edges are unweighted
  if (is.null(E(graph)$weight)) {
    E(graph)$weight <- 1
  }

  # get laplacian matrix
  l <- igraph::laplacian_matrix(graph,
    weight = E(graph)$weight,
    normalization = "unnormalized"
  )

  # compute eigenvalues
  eigenvalues <- base::eigen(as.matrix(l),
    symmetric = TRUE,
    only.values = TRUE
  )$values

  # sort ascending and return second smallest
  eigenvalues <- base::sort(eigenvalues)

  eigenvalues[2]
}

components_algebraic_connectivity <- function(graph) {
  clu <- igraph::components(graph)

  res <- base::lapply(base::seq_len(clu$no), function(i) {
    comp <- igraph::induced_subgraph(g, which(clu$membership == i))
    if (base::length(igraph::V(comp)) > 2) {
      r <- algebraic_connectivity(comp)
    } else {
      r <- 0
    }
    r
  })
  do.call(rbind, res)
}

delta_algebraic_connectivity <- function(graph, baseline) {
  stopifnot(igraph::components(graph)$no == length(baseline))

  if (length(baseline) < 2) {
    res <- algebraic_connectivity(graph)
  } else {
    res <- components_algebraic_connectivity(graph)
  }

  (res - baseline) / baseline * 100 |> as.integer()
}
