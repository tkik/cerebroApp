#' Internal helper to validate a Seurat object and Seurat package version.
#'
#' @param object Object to validate.
#' @return Invisible \code{TRUE} if valid; otherwise throws an error.
#' @noRd
.check_seurat_object <- function(object) {
  if ( !requireNamespace("Seurat", quietly = TRUE) ) {
    stop(
      "The 'Seurat' package is needed for this function to work. Please install it.",
      call. = FALSE
    )
  }

  if ( utils::packageVersion('Seurat') < '3.0.0' ) {
    stop(
      paste0(
        "The installed Seurat package is of version `", utils::packageVersion('Seurat'),
        "`, but at least v3.0 is required."
      ),
      call. = FALSE
    )
  }

  if ( !inherits(object, "Seurat") ) {
    stop(
      paste0(
        "Provided object is of class `", paste(class(object), collapse = ", "),
        "` but must be of class 'Seurat'."
      ),
      call. = FALSE
    )
  }

  if ( object@version < '3.0.0' ) {
    stop(
      paste0(
        "Provided Seurat object has version `", object@version, "` but must be at least 3.0."
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

#' Internal helper to extract an assay matrix from a Seurat object across v3/v4/v5+.
#'
#' @param object A Seurat object.
#' @param assay Assay name.
#' @param layer Layer/slot name (e.g., \code{"counts"}, \code{"data"}, \code{"scale.data"}).
#' @return Matrix (or \code{dgCMatrix}) for the requested assay and layer.
#' @noRd
.get_seurat_assay_matrix <- function(object, assay, layer = "counts") {
  if ( !(assay %in% names(object@assays)) ) {
    stop(
      paste0(
        'Specified assay `', assay, '` could not be found in provided Seurat object.'
      ),
      call. = FALSE
    )
  }

  if ( utils::packageVersion("SeuratObject") >= "5.0.0" ) {
    available_layers <- SeuratObject::Layers(object[[assay]])
    if ( !(layer %in% available_layers) ) {
      # Handle split layers in Assay5 (e.g., counts.1, counts.2) by joining if possible
      matching_layers <- SeuratObject::Layers(object[[assay]], search = paste0("^", layer))
      if ( length(matching_layers) > 0 ) {
        object[[assay]] <- SeuratObject::JoinLayers(object[[assay]], layers = layer)
      } else {
        stop(
          paste0(
            '`', layer, '` layer/slot could not be found in `', assay,
            '` assay of the provided Seurat object.'
          ),
          call. = FALSE
        )
      }
    }
    mat <- try(
      SeuratObject::LayerData(object, assay = assay, layer = layer),
      silent = TRUE
    )
  } else {
    mat <- try(
      Seurat::GetAssayData(object, assay = assay, slot = layer),
      silent = TRUE
    )
  }

  if ( inherits(mat, "try-error") || is.null(mat) || nrow(mat) == 0 || ncol(mat) == 0 ) {
    stop(
      paste0(
        '`', layer, '` matrix could not be found in `', assay,
        '` assay of the provided Seurat object.'
      ),
      call. = FALSE
    )
  }

  mat
}
