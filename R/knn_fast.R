# knn_fast.R

#' @title Nearest Neighbours, Fast
#'
#' @description
#' Exact k nearest neighbours (Euclidean distance) of each row of `query`
#' among the rows of `data`, as `FNN::get.knnx()` returns them. A brute-force
#' search: the dot products of every query with every data row come from
#' matrix products on tiles of rows, in parallel over the queries with OpenMP.
#' For spectra (tens of detectors) this is much faster than a tree search,
#' which does no better than brute force in that many dimensions. On equal
#' distances the lower data row comes first.
#'
#' @param data Numeric matrix, the rows searched.
#' @param query Numeric matrix, the rows whose neighbours are wanted, with the
#'   same columns as `data`.
#' @param k Integer, the number of neighbours.
#' @param threads Integer, OpenMP threads. Default 1.
#'
#' @return A list: `nn.index` (query rows x k, 1-based rows of `data`, nearest
#'   first) and `nn.dist` (the distances).
#'
#' @export

knn.fast <- function( data, query, k, threads = 1L ) {
  data <- as.matrix( data )
  query <- as.matrix( query )
  storage.mode( data ) <- "double"
  storage.mode( query ) <- "double"
  knn_fast_cpp( data, query, as.integer( k ), n_threads = as.integer( max( threads, 1L ) ) )
}
