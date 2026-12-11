#' Remove BCR genes
#'
#' This function removes all B-cell receptor genes from a Seurat object.
#' @param seurat_object A Seurat object
#' @param assay Assay to remove genes from
#' @param backup_assay Name of new assay containing all genes
#' @export
#' @examples
#' KG_remove_BCR(B_cell_dataset, assay = "RNA", backup_assay = "full.counts")
KG_remove_BCR = function(
    seurat_object, 
    assay = "RNA", 
    backup_assay = "full.counts"){
  
  pattern = paste0(
    "^IG[HKL][VDJ]|",
    "^IGHA[1-2]|", 
    "^IGHG[1-4]|", 
    "^IGHD$|", 
    "^IGHM$|", 
    "^IGHE$|", 
    "^IGKC$|", 
    "^IGLC[1-7]|", 
    "^AC233755.1$"
  )
  
  # Save untouched copy of original assay as new assay
  seurat_object[[backup_assay]] = seurat_object[[assay]]
  
  # Identify genes to retain
  features_keep = rownames(seurat_object[[assay]])[!grepl(pattern, rownames(seurat_object[[assay]]))]
  
  # Remove BCR genes
  seurat_object[[assay]] = subset(seurat_object[[assay]], 
                                  features = features_keep)
  
  return(seurat_object)
}
