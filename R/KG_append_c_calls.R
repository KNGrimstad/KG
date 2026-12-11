#' Append immunoglobulin C calls to a Seurat object
#'
#' Appends immunoglobulin constant region (C) calls from B-cell
#' receptor (BCR) V(D)J sequencing data to the metadata of a
#' Seurat object. Heavy chain and, optionally, light chain C calls
#' are assigned to individual cells, together with the number of
#' retained contigs and unique C calls.
#'
#' @param seurat_object A Seurat object to which C call metadata will be appended.
#' @param bcr_data A data frame containing BCR V(D)J sequencing data, with one row per contig. Must contain a cell identifier column and the columns locus and c_call. If productive is TRUE, a productive column must also be present.
#' @param productive Logical indicating whether to retain only productive contigs. Defaults to TRUE.
#' @param single_contig_only Logical indicating whether to assign NA to C calls for cells with more than one retained contig per chain type. Defaults to TRUE. No cells are removed from the Seurat object.
#' @param append_IgL Logical indicating whether to append immunoglobulin light chain C calls in addition to heavy chain C calls. Defaults to TRUE.
#' @param identifier Character string specifying the name of the cell identifier column in bcr_data. Cell identifiers must correspond to cell names in the Seurat object. Defaults to "cell_id".
#'
#' @details
#' Heavy chain C calls are obtained from contigs assigned to the IGH locus. Light chain C calls are obtained from contigs assigned to the IGK or IGL loci. Only C calls consistent with the corresponding locus are considered valid.
#'
#' A C call is assigned only when a single unique, nonmissing, and valid C call is present for the corresponding chain type. Cells with multiple distinct C calls are assigned NA, irrespective of the single_contig_only argument.
#'
#' When single_contig_only is TRUE, cells with multiple retained contigs for a given chain type are also assigned NA for that chain. Multiple contigs do not necessarily indicate a cellular doublet.
#'
#' Contig counts include retained contigs with missing or invalid C calls, whereas unique C call counts include only valid, nonmissing C calls.
#'
#' Cells without corresponding retained contigs are assigned NA for C calls and zero for contig and C call counts.
#'
#' @return A Seurat object with the following additional metadata columns:
#'   \describe{
#'     \item{IgH_c_call}{Assigned immunoglobulin heavy chain C call.}
#'     \item{IgH_n_contigs}{Number of retained heavy chain contigs.}
#'     \item{IgH_n_c_calls}{Number of unique valid heavy chain C calls.}
#'     \item{IgL_c_call}{Assigned immunoglobulin light chain C call.}
#'     \item{IgL_n_contigs}{Number of retained light chain contigs.}
#'     \item{IgL_n_c_calls}{Number of unique valid light chain C calls.}
#'   }
#'   Light chain metadata columns are added only when append_IgL is TRUE.
#'
#' @import dplyr
#' @importFrom rlang .data
#' @export
#'
#' @examples
#' \dontrun{
#' seurat_object <- KG_append_c_calls(seurat_object, bcr_data)
#'
#' # Retain unambiguous C calls from cells with multiple contigs
#' seurat_object <- KG_append_c_calls(
#'   seurat_object,
#'   bcr_data,
#'   single_contig_only = FALSE
#' )
#'
#' # Append heavy chain metadata only
#' seurat_object <- KG_append_c_calls(
#'   seurat_object,
#'   bcr_data,
#'   append_IgL = FALSE
#' )
#' }
KG_append_c_calls = function(
    seurat_object,
    bcr_data,
    productive = TRUE,
    single_contig_only = TRUE,
    append_IgL = TRUE,
    identifier = "cell_id"
) {

  stopifnot(
    !is.null(seurat_object),
    !is.null(bcr_data),
    all(c(identifier, "locus", "c_call") %in% names(bcr_data))
  )

  cells = colnames(seurat_object)

  bcr = bcr_data %>%
    as.data.frame() %>%
    mutate(
      cell = as.character(.data[[identifier]]),
      c_call = trimws(as.character(c_call))
    ) %>%
    filter(
      !is.na(cell),
      cell %in% cells
    )

  # Retain only productive sequences
  if (productive) {
    stopifnot("productive" %in% names(bcr))

    bcr = bcr %>%
      filter(
        toupper(as.character(.data$productive)) %in%
          c("TRUE", "T", "1")
      )
  }

  # Function to summarise chains per cell
  summarise_chains = function(df) {

    df %>%
      group_by(cell) %>%
      summarise(

        n_contigs = n(),

        n_c_calls = n_distinct(
          c_call[!is.na(c_call) & c_call != ""]
        ),

        c_call = {

          calls = unique(
            c_call[!is.na(c_call) & c_call != ""]
          )

          if (length(calls) == 1) {
            calls
          } else {
            NA_character_
          }
        },

        .groups = "drop"
      ) %>%
      mutate(
        c_call = if (single_contig_only) {
          if_else(n_contigs == 1L, c_call, NA_character_)
        } else {
          c_call
        }
      )
  }

  # Heavy chains
  igh = bcr %>%
    filter(locus == "IGH") %>%
    mutate(
      c_call = if_else(
        grepl("^IGH", c_call),
        c_call,
        NA_character_
      )
    ) %>%
    summarise_chains()

  # Construct metadata in exactly the same order as Seurat
  meta = data.frame(row.names = cells)

  idx = match(cells, igh$cell)

  meta$IgH_c_call = igh$c_call[idx]
  meta$IgH_n_contigs = coalesce(igh$n_contigs[idx], 0L)
  meta$IgH_n_c_calls = coalesce(igh$n_c_calls[idx], 0L)

  # Light chains
  if (append_IgL) {

    igl = bcr %>%
      filter(locus %in% c("IGK", "IGL")) %>%
      mutate(
        c_call = if_else(
          (locus == "IGK" & grepl("^IGK", c_call)) |
          (locus == "IGL" & grepl("^IGL", c_call)),
          c_call,
          NA_character_
        )
      ) %>%
      summarise_chains()

    idx = match(cells, igl$cell)

    meta$IgL_c_call = igl$c_call[idx]
    meta$IgL_n_contigs = coalesce(igl$n_contigs[idx], 0L)
    meta$IgL_n_c_calls = coalesce(igl$n_c_calls[idx], 0L)
  }

  # Append metadata
  seurat_object = Seurat::AddMetaData(
    object = seurat_object,
    metadata = meta
  )

  return(seurat_object)
}
