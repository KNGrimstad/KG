#' Lollipop plot for DEGs
#'
#' Generates a horizontal lollipop plot of log fold changes for selected genes from differential gene expression results. Genes are colored according to the direction of their log fold change and statistical significance.
#'
#' @param de_object A data frame containing differential gene expression results.
#' @param genes Character vector of gene names or identifiers to plot. Genes are displayed from top to bottom in the order specified.
#' @param gene_col Character string specifying the name of the gene column in the data frame.
#' @param fc_col Character string specifying the name of the log fold change column in the data frame.
#' @param padj_col Character string specifying the name of the adjusted P value or FDR column in the data frame.
#' @param padj_thresh Numeric threshold for the adjusted P value or FDR. Defaults to 0.05.
#' @param cols Character vector of three colors for genes not meeting the significance criteria, significantly downregulated genes, and significantly upregulated genes, respectively.
#' @param point_size Size of the gene points. Defaults to 6.
#' @param line_width Width of the line segments connecting the gene points to zero. Defaults to 1.
#' @param title Character string specifying the plot title. Defaults to NULL.
#'
#' @details
#' Genes with an adjusted P value below padj_thresh are colored according to the direction of their log fold change. Genes that do not meet the significance threshold, have missing adjusted P values, or have a log fold change of zero are displayed in light gray by default. No minimum absolute log fold change threshold is applied.
#'
#' Gene identifiers not present in de_object are omitted with a warning.
#'
#' @return A ggplot object.
#'
#' @import dplyr
#' @import ggplot2
#' @importFrom rlang .data
#' @export
#'
#' @examples
#' deg_df <- data.frame(
#'   gene = c("GeneA", "GeneB", "GeneC", "GeneD", "GeneE"),
#'   logFC = c(-2.5, -1.5, 0.2, 1.8, 3.2),
#'   FDR = c(0.001, 0.01, 0.8, 0.02, 0.0001)
#' )
#'
#' KG_lollipop(deg_df, genes = c("GeneA", "GeneC", "GeneE"))
#'
#' KG_lollipop(
#'   deg_df,
#'   genes = c("GeneE", "GeneD", "GeneA"),
#'   title = "Selected DEGs"
#' )
KG_lollipop = function(
    de_object,
    genes,
    gene_col = "gene",
    fc_col = "logFC",
    padj_col = "FDR",
    padj_thresh = 0.05,
    cols = c("lightgray", "steelblue", "firebrick"),
    point_size = 6,
    line_width = 1,
    title = NULL
){

  # Input validation
  if (!is.data.frame(de_object)) {
    stop("de_object must be a data frame.")
  }

  required_cols = c(gene_col, fc_col, padj_col)
  missing_cols = setdiff(required_cols, names(de_object))

  if (length(missing_cols) > 0) {
    stop(
      "The following required columns are missing from de_object: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  if (!is.character(genes) || length(genes) == 0 ||
      anyNA(genes)) {
    stop("genes must be a nonempty character vector without NAs.")
  }

  if (!is.numeric(de_object[[fc_col]]) ||
      !is.numeric(de_object[[padj_col]])) {
    stop("Fold change and adjusted P value columns must be numeric.")
  }

  if (!is.numeric(padj_thresh) ||
      length(padj_thresh) != 1 ||
      !is.finite(padj_thresh) ||
      padj_thresh <= 0 ||
      padj_thresh > 1) {
    stop("padj_thresh must be greater than 0 and no greater than 1.")
  }

  if (length(cols) != 3) {
    stop("cols must contain exactly three colors.")
  }

  genes = unique(genes)

  # Check for missing genes
  missing_genes = setdiff(genes, de_object[[gene_col]])

  if (length(missing_genes) == length(genes)) {
    stop("None of the specified genes were found in de_object.")
  }

  if (length(missing_genes) > 0) {
    warning(
      "The following genes were not found in de_object: ",
      paste(missing_genes, collapse = ", ")
    )
  }

  # Prepare plotting data
  plot_df = de_object %>%
    ungroup() %>%
    filter(.data[[gene_col]] %in% genes) %>%
    mutate(
      gene = factor(.data[[gene_col]], levels = rev(unique(genes))),
      highlight = case_when(
        .data[[padj_col]] < padj_thresh &
          .data[[fc_col]] < 0 ~ "DOWN",
        .data[[padj_col]] < padj_thresh &
          .data[[fc_col]] > 0 ~ "UP",
        TRUE ~ "NS"
      )
    )

  # Check for duplicate gene records
  if (anyDuplicated(plot_df$gene)) {
    stop("Multiple records were found for one or more selected genes.")
  }

  # Construct plot
  p = ggplot(plot_df, aes(x = .data[[fc_col]], y = .data$gene)) +
    geom_vline(
      xintercept = 0,
      linetype = 2,
      color = "gray50"
    ) +
    geom_segment(
      aes(
        x = 0,
        xend = .data[[fc_col]],
        y = .data$gene,
        yend = .data$gene
      ),
      color = "gray25",
      linewidth = line_width
    ) +
    geom_point(
      aes(fill = .data$highlight),
      shape = 21,
      size = point_size,
      color = "black"
    ) +
    scale_fill_manual(
      values = c(
        "NS" = cols[1],
        "DOWN" = cols[2],
        "UP" = cols[3]
      )
    ) +
    theme_bw() +
    labs(
      x = fc_col,
      y = NULL,
      fill = "Direction",
      title = title
    ) +
    theme(
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_text(color = "black", face = "italic"),
      legend.position = "none"
    )

  return(p)
}
