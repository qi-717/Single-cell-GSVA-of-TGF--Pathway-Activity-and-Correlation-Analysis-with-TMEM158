cor_pathway <- function(LM_score, gsvaH, meta) {
  library(dplyr)
 
  id <- intersect(colnames(gsvaH), colnames(LM_score))
  lm <- LM_score[, id, drop = FALSE]
  h  <- gsvaH[, id, drop = FALSE]
 
  cancer <- data.frame(sample = id)
  cancer <- left_join(cancer, meta[, c(1, 3)], by = "sample")
  CA <- unique(cancer$`cancer type abbreviation`)
  CA <- CA[!is.na(CA)]   
  
  pathways <- rownames(h)
  
 
  result_cor <- matrix(NA, nrow = length(pathways), ncol = length(CA),
                       dimnames = list(pathways, CA))
  result_p   <- matrix(NA, nrow = length(pathways), ncol = length(CA),
                       dimnames = list(pathways, CA))
  
  for (c in CA) {
    samples_c <- cancer$sample[cancer$`cancer type abbreviation` == c]
    
    lm_c <- as.numeric(lm[, samples_c])
    
    for (p in pathways) {
      h_c <- as.numeric(h[p, samples_c])
      ct <- suppressWarnings(cor.test(h_c, lm_c, method = "spearman"))
      result_cor[p, c] <- ct$estimate
      result_p[p, c]   <- ct$p.value
    }
  }
  
  return(list(coef = result_cor, pValue = result_p))
}
