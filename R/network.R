##MAna module: network.R
##One of the R/ modules concatenated into the single-file distribution
##  func.R by tools/build_func.R; edit the modules, then rebuild.


##build.network: co-occurrence network from aligned correlation and p matrices
##Usage: build.network(cor_matrix, p_matrix, p.cutoff = 0.05, cor.cutoff = 0.6,
##                     cor.perfect = 0.9999, p.adjust.method = "BH")
##The two matrices must share the same square shape and dimnames; the upper
##  triangle is turned into an explicit edge table (ID1 / ID2 / cor / p).
##' Co-occurrence network from aligned correlation and p-value matrices.
##' @param cor_matrix square correlation matrix with dimnames.
##' @param p_matrix square p-value matrix with identical dimnames.
##' @param p.cutoff adjusted p cutoff for edges (default 0.05).
##' @param cor.cutoff minimum |cor| for edges (default 0.6).
##' @param cor.perfect exclude |cor| above this (default 0.9999).
##' @param p.adjust.method p value adjustment (default "BH").
##' @return A mana_network list: networkGraph (igraph), eig / eigColor / bet /
##'   betColor, the `edges` table (ID1 / ID2 / cor / p) and the `topo` table
##'   (ID / eig / bet).
##' @examples
##' cm <- stats::cor(mana_example()$profile[, 1:6])
##' pm <- matrix(0.001, 6, 6, dimnames = dimnames(cm))
##' build.network(cm, pm, cor.cutoff = 0.1)
build.network <- function(cor_matrix,
                          p_matrix,
                          p.cutoff = 0.05,
                          cor.cutoff = 0.6,
                          cor.perfect = 0.9999,
                          p.adjust.method = "BH") {
  need.packages("igraph")
  cor_matrix <- as.matrix(cor_matrix)
  p_matrix <- as.matrix(p_matrix)
  if (!is.numeric(cor_matrix) || !is.numeric(p_matrix)) {
    stop("cor_matrix and p_matrix must be numeric", call. = FALSE)
  }
  if (nrow(cor_matrix) != ncol(cor_matrix)) {
    stop("cor_matrix must be square", call. = FALSE)
  }
  if (!identical(dim(cor_matrix), dim(p_matrix))) {
    stop("cor_matrix and p_matrix must have identical dimensions", call. = FALSE)
  }
  if (is.null(rownames(cor_matrix)) || is.null(colnames(cor_matrix))) {
    stop("cor_matrix must have row and column names (variable IDs)", call. = FALSE)
  }
  if (!identical(rownames(cor_matrix), colnames(cor_matrix))) {
    stop("cor_matrix row and column names must be identical", call. = FALSE)
  }
  if (!identical(dimnames(cor_matrix), dimnames(p_matrix))) {
    stop("cor_matrix and p_matrix must carry identical dimnames", call. = FALSE)
  }
  ##Build the edge table from the upper triangle, by name and never by position
  idx <- which(upper.tri(cor_matrix), arr.ind = TRUE)
  cor_p_table <- data.frame(
    ID1 = rownames(cor_matrix)[idx[, 1]],
    ID2 = colnames(cor_matrix)[idx[, 2]],
    cor = cor_matrix[idx],
    p = p_matrix[idx],
    stringsAsFactors = FALSE
  )
  cor_p_table$p <- stats::p.adjust(cor_p_table$p, method = p.adjust.method)
  cor_p_table <- subset(cor_p_table, subset = cor_p_table$p < p.cutoff)
  cor_p_table <- subset(cor_p_table, subset = abs(cor_p_table$cor) < cor.perfect)
  cor_p_table <- subset(cor_p_table, subset = abs(cor_p_table$cor) > cor.cutoff)
  if (nrow(cor_p_table) == 0) {
    stop("no pair passes the filters (adjusted p < ", p.cutoff, ", |cor| > ", cor.cutoff,
         ", |cor| < ", cor.perfect, "); relax the cutoffs", call. = FALSE)
  }
  network_graph <-
    igraph::graph_from_edgelist(as.matrix(cor_p_table[, c("ID1", "ID2")]), directed = FALSE)
  network_graph <- igraph::set_edge_attr(network_graph, "weight",
                                         value = abs(cor_p_table$cor))
  network_graph <- igraph::simplify(network_graph)

  fine = 100
  palette = grDevices::colorRampPalette(c("#56B4E9", "#E69F00"))

  eig <- igraph::eigen_centrality(network_graph)$vector
  eigColor <- palette(fine)[as.numeric(cut(eig, breaks = fine))]
  bet <- igraph::betweenness(network_graph)
  betColor <- palette(fine)[as.numeric(cut(bet, breaks = fine))]

  result <- list()
  result["networkGraph"] <- list(network_graph)
  result["eig"] <- list(eig)
  result["eigColor"] <- list(eigColor)
  result["bet"] <- list(bet)
  result["betColor"] <- list(betColor)

  topo <- data.frame(
    ID = names(eig),
    eig = as.numeric(eig),
    bet = as.numeric(bet[names(eig)]),
    stringsAsFactors = FALSE
  )

  return(mana_network(result, edges = cor_p_table, topo = topo,
                      call = match.call()))
}
