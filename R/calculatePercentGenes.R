#' @title
#' Calculate percentage of transcripts of gene list.
#'
#' @description
#' Get percentage of transcripts of gene list compared to all transcripts per
#' cell.
#'
#' @param object Seurat object.
#' @param assay Assay to pull counts from; defaults to 'RNA'. Only relevant in
#' Seurat v3.0 or higher since the concept of assays wasn't implemented before.
#' @param genes List(s) of genes.
#'
#' @return
#' List of lists containing the percentages of expression for each provided
#' gene list.
#'
#' @examples
#' pbmc <- readRDS(system.file("extdata/v1.3/pbmc_seurat.rds",
#'   package = "cerebroApp"))
#' pbmc <- calculatePercentGenes(
#'   object = pbmc,
#'   assay = 'RNA',
#'   genes = list('example' = c('FCN1','CD3D'))
#' )
#'
#' @importFrom Matrix colSums
#' @importFrom pbapply pblapply
#'
#' @export
#'
calculatePercentGenes <- function(
  object,
  assay = 'RNA',
  genes
) {

  ##--------------------------------------------------------------------------##
  ## safety checks before starting to do anything
  ##--------------------------------------------------------------------------##

  .check_seurat_object(object)

  counts_matrix <- .get_seurat_assay_matrix(object, assay = assay, layer = "counts")

  ##--------------------------------------------------------------------------##
  ## get for every supplied gene list, get the genes that are present in the
  ## data set and calculate the percentage of transcripts that they account for
  ##--------------------------------------------------------------------------##

  total_counts <- Matrix::colSums(counts_matrix)
  result <- pbapply::pblapply(
    genes,
    function(x) {
      genes_here <- intersect(x, rownames(counts_matrix))
      if ( length(genes_here) == 0 ) {
        rep(0, ncol(counts_matrix))
      } else if ( length(genes_here) == 1 ) {
        as.numeric(counts_matrix[genes_here,]) / total_counts
      } else {
        Matrix::colSums(counts_matrix[genes_here,]) / total_counts
      }
    }
  )

  ##--------------------------------------------------------------------------##
  ## return list with results
  ##--------------------------------------------------------------------------##
  return(result)
}
