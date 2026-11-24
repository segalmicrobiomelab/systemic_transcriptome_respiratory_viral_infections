
module_deg_enrichment_fisher <- function(module_df, deg_genes, universe_genes) {
 
  stopifnot(all(c("Module", "Id") %in% colnames(module_df)))
  
  universe_genes <- unique(na.omit(universe_genes))
  deg_genes <- intersect(unique(na.omit(deg_genes)), universe_genes)
  
  modules <- unique(module_df$Module)
  out <- list()
  
  for (m in modules) {
    module_genes <- unique(module_df$Id[module_df$Module == m])
    module_genes <- intersect(na.omit(module_genes), universe_genes)
    
    if (length(module_genes) < 2) next
    
    module_deg <- intersect(module_genes, deg_genes)
    
    a <- length(module_deg)
    b <- length(module_genes) - a
    c <- length(deg_genes) - a
    d <- length(universe_genes) - a - b - c
    
    if (min(a, b, c, d) < 0) {
      stop("Invalid contingency table for module: ", m)
    }
    
    mat <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE)
    
    ft <- fisher.test(mat, alternative = "greater")
    
    out[[as.character(m)]] <- data.frame(
      Module = m,
      DEG_in_Module = a,
      Module_size = a + b,
      DEG_total = length(deg_genes),
      GeneRatio = a / (a + b),
      BgRatio = length(deg_genes) / length(universe_genes),
      pvalue = max(ft$p.value, .Machine$double.xmin),
      DEG_list = paste(module_deg, collapse = "/"),
      stringsAsFactors = FALSE)
  }
  
  if (length(out) == 0) {
    return(data.frame())
  }
  
  out_df <- do.call(rbind, out)
  rownames(out_df) <- NULL
  out_df$p.adjust <- p.adjust(out_df$pvalue, method = "BH")
  
  out_df
}


module_pathway_enrichment <- function(module_df, t2g, universe_genes, deg_genes) {

  stopifnot(all(c("Module", "Id") %in% colnames(module_df)), all(c("Term", "Symbol") %in% colnames(t2g)))
  
  universe_genes <- unique(na.omit(universe_genes))
  deg_genes <- intersect(unique(na.omit(deg_genes)), universe_genes)
  
  # Restrict pathway annotations to the tested universe
  t2g_sub <- unique(t2g[!is.na(t2g$Term) & !is.na(t2g$Symbol) & t2g$Symbol %in% universe_genes, c("Term", "Symbol"), drop = FALSE])
  
  term2genes <- split(t2g_sub$Symbol, t2g_sub$Term)
  modules <- unique(module_df$Module)
  
  out_list <- list()
  
  for (m in modules) {
    module_genes <- unique(module_df$Id[module_df$Module == m])
    module_genes <- intersect(na.omit(module_genes), universe_genes)
    
    if (length(module_genes) < 2) next
    
    module_deg <- intersect(module_genes, deg_genes)
    
    if (length(module_deg) == 0) next
    
    module_deg <- intersect(module_genes, deg_genes)
    module_size <- length(module_genes)
    deg_in_module <- length(module_deg)
    
    term_results <- lapply(names(term2genes), function(term) {
      term_genes <- unique(term2genes[[term]])

      # Contingency table: module DEG status vs pathway membership
      a <- sum(module_genes %in% term_genes & module_genes %in% deg_genes)
      if (a < 2) return(NULL)
      b <- deg_in_module - a  
      c <- sum(term_genes %in% deg_genes & !(term_genes %in% module_genes))    
      d <- length(universe_genes) - a - b - c
      
      if (min(a, b, c, d) < 0) {
        stop("Invalid contingency table for module ", m, " and pathway ", term)
      }
      
      ft <- fisher.test(
        matrix(c(a, b, c, d), nrow = 2, byrow = TRUE),
        alternative = "greater"
      )
      
      data.frame(
        Module = m,
        Term = term,
        DEG_in_pathway = a,
        Module_size = length(module_genes),
        DEG_in_module = length(module_deg),
        Pathway_size = length(term_genes),
        pvalue = max(ft$p.value, .Machine$double.xmin),
        Pathway_DEG_list = paste(module_genes[module_genes %in% term_genes & module_genes %in% deg_genes], collapse = "/"),
        stringsAsFactors = FALSE)
    })
    
    term_results <- Filter(Negate(is.null), term_results)
    
    if (length(term_results) > 0) {
      out_list[[as.character(m)]] <- do.call(rbind, term_results)
    }
  }
  
  if (length(out_list) == 0) {
    return(data.frame())
  }
  
  out_df <- do.call(rbind, out_list)
  rownames(out_df) <- NULL
  
  # Adjust across all tested module-pathway combinations
  out_df$p.adjust <- p.adjust(out_df$pvalue, method = "BH")
  
  out_df
}
