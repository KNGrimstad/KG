#' Volcano plot for DEGs.
#'
#' Generates a volcano plot from a data frame of differential gene expression results. Genes are colored according to logFC and adjusted P value thresholds. Selected genes and/or top upregulated and downregulated genes can optionally be labeled. 
#' 
#' @param de_object A data frame containing differential gene expression results.
#' @param gene_col Character string specifying the name of the gene column in the data frame.
#' @param fc_col Character string specifying the name of the logFC column in the data frame.
#' @param fc_thresh Numeric vector of length two specifying the lower and upper thresholds for logFC.
#' @param padj_col Character string specifying the name of the adjusted P value/FDR column in the data frame.
#' @param padj_thresh Numeric threshold for adjusted P value/FDR.
#' @param cols Character vector of three colors for genes not meeting significance thresholds, significantly downregulated genes, and significantly upregulated genes, respectively.
#' @param title Character string specifying the plot title. Defaults to NULL.
#' @param genes_highlight Character vector of gene names or identifiers to label, regardless of statistical significance. 
#' @param label_top_n Number of significant genes to label in each direction, ranked by logFC. Defaults to 0.
#' @param label_size Size of the gene labels.
#' @param max_overlaps Maximum number of overlaps with other labels or data points before a gene label is excluded. Set to Inf to prevent labels from being excluded based on this criterion.
#' @param segment_col Color of the line segments connecting gene labels to their corresponding data points. Set to NA to hide the segments.
#' @param min_segment_length Minimum length of the line segments connecting gene labels to their corresponding data points, in lines. Set to 0 to draw all segments. 
#' @return A ggplot object.
#' @import dplyr
#' @import ggplot2
#' @importFrom rlang .data
#' @export
#'
#' @examples
#' deg_df = data.frame(
#'  gene = c("GeneA", "GeneB", "GeneC", "GeneD", "GeneE"),
#'  logFC = c(-2.5, -1.5, 0.2, 1.8, 3.2),
#'  FDR = c(0.001, 0.01, 0.8, 0.02, 0.0001)
#' )
#' 
#' KG_deg_volcano(deg_df)
#' KG_deg_volcano(deg_df, label_top_n = 2)
#' KG_deg_volcano(deg_df, genes_highlight = "GeneC)
KG_deg_volcano = function(
    de_object, 
    gene_col = "gene",
    fc_col = "logFC", 
    fc_thresh = c(-1, 1), 
    padj_col = "FDR", 
    padj_thresh = 0.05,
    cols = c("lightgray", "steelblue", "firebrick"), 
    title = NULL,
    genes_highlight = NULL,
    label_top_n = 0,
    label_size = 3.5,
    max_overlaps = 100, 
    segment_col = NA, 
    min_segment_length = 0.5
){
  
  de_object = de_object %>%
    mutate(
      highlight = case_when(
        .data[[fc_col]] < fc_thresh[1] & .data[[padj_col]] < padj_thresh ~ "DOWN",
        .data[[fc_col]] > fc_thresh[2] & .data[[padj_col]] < padj_thresh ~ "UP",
        TRUE ~ "FALSE"
      ),
      neglog_p = -log(.data[[padj_col]])
    )
  
  label_list = list()
  
  # Top UP/DOWN genes by logFC
  if(label_top_n > 0){
    
    up_df = de_object %>%
      filter(highlight == "UP") %>%
      arrange(desc(.data[[fc_col]])) %>%
      slice_head(n = label_top_n)
    
    down_df = de_object %>%
      filter(highlight == "DOWN") %>%
      arrange(.data[[fc_col]]) %>%
      slice_head(n = label_top_n)
    
    label_list[[length(label_list) + 1]] = up_df
    label_list[[length(label_list) + 1]] = down_df
  }
  
  # Label specific genes
  if(!is.null(genes_highlight)){
    highlight_df = de_object %>%
      filter(.data[[gene_col]] %in% genes_highlight)
    
    label_list[[length(label_list) + 1]] = highlight_df
  }
  
  # Combine label data
  label_df = NULL
  if(length(label_list) > 0){
    label_df = bind_rows(label_list) %>%
      distinct(.data[[gene_col]], .keep_all = TRUE)
  }
  
  p = ggplot(de_object, aes(x = .data[[fc_col]], y = neglog_p,
                            fill = highlight, color = highlight)) +
    geom_point(shape = 21, stroke = 0.1) +
    scale_color_manual(values = c("UP" = "black", 
                                  "DOWN" = "black", 
                                  "FALSE" = NA)) + 
    scale_fill_manual(values = c("UP" = cols[3], 
                                 "DOWN" = cols[2], 
                                 "FALSE" = cols[1])) + 
    theme_bw() + 
    ggtitle(title) +
    labs(x = fc_col, y = paste0("-log(", padj_col, ")")) +
    geom_vline(xintercept = fc_thresh[1], lty = 2, alpha = 0.35) +
    geom_vline(xintercept = fc_thresh[2], lty = 2, alpha = 0.35) +
    geom_hline(yintercept = -log(padj_thresh), lty = 2, alpha = 0.35) +
    theme(
      legend.position = "none", 
      axis.text = element_text(color = "black", size = 12), 
      axis.title = element_text(color = "black", size = 14)
    )
  
  if(!is.null(label_df) && nrow(label_df) > 0){
    p = p +
      ggrepel::geom_text_repel(
        
        data = label_df,
        aes(label = .data[[gene_col]]),
        color = "black",
        size = label_size,
        max.overlaps = max_overlaps,
        segment.colour = segment_col,
        min.segment.length = min_segment_length,
        box.padding = 0.35,
        point.padding = 0.2,
        segment.alpha = 0.5,
        show.legend = FALSE
      )
  }
  
  return(p)
}
