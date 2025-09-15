# creating new version of the function grabbing the information anyway
safe_QueryBrenda <- function(brenda_tbl, ec) {
  res <- tryCatch({
    QueryBrenda(brenda_tbl, EC = ec)
  }, error = function(e) {
    message("Error querying BRENDA for EC ", ec, ": ", e$message)
    return(NULL)
  })
  
  # Handle empty results too
  if (is.null(res) || length(res) == 0) {
    message("The EC number ", ec, " is not in the BRENDA DB")
    return(NULL)
  }
  
  return(res[[1]])
}


# Main function to build compound-KO-role-confidence table from ec_map
safe_kegg_get <- function(entry_id, retries = 3, wait_sec = 5) {
  for (i in seq_len(retries)) {
    result <- tryCatch(keggGet(entry_id), error = function(e) NULL)
    if (!is.null(result) && length(result) > 0 && !is.null(result[[1]])) return(result[[1]])
    Sys.sleep(wait_sec)
  }
  return(NULL)
}  


create_name_to_cid_lookup <- function(expanded_df) {
  lookup_vec <- setNames(expanded_df$compound_id, expanded_df$norm_synonym)
  return(lookup_vec)
}

#ECs - is a vector of unique EC numbers in the sample of interest
#brenda_tbl - to be downloaded from Brenda db or using BrendaDb library
#kegg_compounds_df_exp - a data table with kegg compounds and glycans and synonyms
#kegg_rxn_dt - prepared table of kegg reactions
#pathway_prior_dt -  pathway reaction map formula
#verbose = TRUE if information neede

build_cmpd_ec_role_table <- function(
    ECs, brenda_tbl, kegg_compounds_df_exp, kegg_rxn_dt, pathway_prior_dt, verbose = TRUE
) {
  `%||%` <- function(x, y) {
    if (!is.null(x)) x else y
  }
  unique_ecs <- unique(ECs)
  cmpd_list <- list()
  name_to_cid_lookup <- create_name_to_cid_lookup(kegg_compounds_df_exp)
  
  for (ec in unique_ecs) {
    if (verbose) cat("Processing EC", ec, "\n")
    
    entry <- safe_kegg_get(ec)
    substrates <- entry$SUBSTRATE
    products   <- entry$PRODUCT
    
    ec_rxns <- kegg_rxn_dt[EC == ec]
    
    enzyme_subs  <- if (!is.null(substrates)) unlist(regmatches(substrates, gregexpr("[CG]\\d{5}", substrates))) else character()
    enzyme_prods <- if (!is.null(products))   unlist(regmatches(products,   gregexpr("[CG]\\d{5}", products)))   else character()
    
    has_subs_prods <- length(enzyme_subs) > 0 || length(enzyme_prods) > 0
    has_rxns       <- nrow(ec_rxns) > 0
    
    # Case 1: no reactions, but enzyme entry has substrates/products
    if (has_subs_prods && !has_rxns) {
      if (verbose) cat("  - No reaction IDs; using enzyme substrate/product data directly\n")
      for (s in enzyme_subs) {
        cmpd_list[[length(cmpd_list) + 1]] <- data.table(
          EC = ec, Compound = s, Role = "substrate", Stoichiometry = -1,
          Confidence = "moderate", Source = "kegg_enzyme_entry",
          Reaction_ID = NA_character_, Equation = entry$REACTION %||% NA_character_
        )
      }
      for (p in enzyme_prods) {
        cmpd_list[[length(cmpd_list) + 1]] <- data.table(
          EC = ec, Compound = p, Role = "product", Stoichiometry = 1,
          Confidence = "moderate", Source = "kegg_enzyme_entry",
          Reaction_ID = NA_character_, Equation = entry$REACTION %||% NA_character_
        )
      }
    }
    
    # Case 2: have reactions
    if (has_rxns) {
      if (verbose) cat(" Using enzyme substrate/product data from reaction\n")
      
      entry_brenda <- NULL ## this is important, do not remove it
      brenda_is_needed <- FALSE  ## this is important, do not remove it
      
      for (i in seq_len(nrow(ec_rxns))) {
        row <- ec_rxns[i]
        left        <- row$Left_Compounds[[1]]
        right       <- row$Right_Compounds[[1]]
        left_coefs  <- row$Left_Coefficients[[1]]
        right_coefs <- row$Right_Coefficients[[1]]
        reaction_id <- row$Reaction_ID
        is_uni      <- row$Is_Unidirectional
        
        direction  <- NULL
        dir_source <- NULL

 
        # 2.1: Unidirectional KEGG equation => forward
        if (is_uni) {
          if (verbose) cat("The reaction was unidirectional\n")
          
          direction  <- "forward"
          dir_source <- "kegg_rxn"
          confidence <- "high"
        }
        
        # 2.2: Use enzyme SUBSTRATE/PRODUCT side overlap if still unresolved
        if (is.null(direction) && has_subs_prods) {
          if (verbose) cat("Trying enzyme SUBSTRATE/PRODUCT side overlap to resolve reaction\n")
          # Check for a clear forward direction
          if (sum(left %in% enzyme_subs) > 0 && 
              sum(right %in% enzyme_prods) > 0 && 
              sum(left %in% enzyme_prods) < sum(left %in% enzyme_subs) && 
              sum(right %in% enzyme_subs) < sum(right %in% enzyme_prods)) {
            direction <- "forward"
            dir_source <- "kegg_enzyme & kegg_rxn"
            confidence <- "high"
          } 
          # Check for a clear reverse direction
          if (sum(left %in% enzyme_prods) > 0 && 
                   sum(right %in% enzyme_subs) > 0 &&
                   sum(left %in% enzyme_subs) < sum(left %in% enzyme_prods) &&
                   sum(right %in% enzyme_prods) < sum(right %in% enzyme_subs)) {
            direction <- "reverse"
            dir_source <- "kegg_enzyme & kegg_rxn"
            confidence <- "high"
          }
        }
        
        # 2.3: Try BRENDA if still unresolved and reaction reversible
        if (is.null(direction) && !is_uni) {
          if (verbose) cat("  Trying Brenda to resolve reaction\n")
          
          if (!brenda_is_needed) {
            entry_brenda <- safe_QueryBrenda(brenda_tbl, ec)
            brenda_is_needed <- TRUE
          }
          
          if (!is.null(entry_brenda) && !is.null(entry_brenda$interactions$substrate.product) && !is.na(entry_brenda$interactions$substrate.product)) {
            sp_tbl <- entry_brenda$interactions$substrate.product
            if (nrow(sp_tbl) > 0) {
              dir_info <- infer_direction_from_brenda(
                ec = ec,
                left_compounds  = left,
                right_compounds = right,
                sp_tbl = sp_tbl,
                name_to_cid_lookup = name_to_cid_lookup
              )
              if (nrow(dir_info) > 0 && dir_info$Direction[1] %in% c("forward","reverse")) {
                direction  <- dir_info$Direction[1]
                dir_source <- "brenda"
                confidence <- dir_info$Confidence[1]
              }
            }
          }
        }
        
        # 2.4: LAST RESORT – use pathway prior if still unresolved
        if (is.null(direction) && !is.null(pathway_prior_dt)) {
          if (verbose) cat(" Trying Pathway-level resolution\n")
          pri <- pathway_prior_dt[.(reaction_id)]
          if (nrow(pri) > 0 && any(pri$KGML_Direction == "forward")) {
            direction  <- "forward"
            dir_source <- "kegg_pathway_prior"
            confidence <- "low"
          }
          if (nrow(pri) > 0 && any(pri$KGML_Direction == "reverse")) {
            direction  <- "reverse"
            dir_source <- "kegg_pathway_prior"
            confidence <- "low"
          }
        }
        
        # default
        if (is.null(direction)) { direction <- "ambiguous"; dir_source <- "unknown"; confidence<-"NA" }
        
        # Emit roles with stoichiometry
        if (direction %in% c("forward", "ambiguous")) {
          for (j in seq_along(left)) {
            cmpd_list[[length(cmpd_list)+1]] <- data.table(
              EC = ec, Compound = left[j], Role = "substrate",
              Confidence = confidence, Source = dir_source,
              Reaction_ID = reaction_id, Stoichiometry = -left_coefs[j]
            )
          }
          for (j in seq_along(right)) {
            cmpd_list[[length(cmpd_list)+1]] <- data.table(
              EC = ec, Compound = right[j], Role = "product",
              Confidence = confidence, Source = dir_source,
              Reaction_ID = reaction_id, Stoichiometry = right_coefs[j]
            )
          }
        }
        if (direction %in% c("reverse", "ambiguous")) {
          for (j in seq_along(right)) {
            cmpd_list[[length(cmpd_list)+1]] <- data.table(
              EC = ec, Compound = right[j], Role = "substrate",
              Confidence = confidence, Source = dir_source,
              Reaction_ID = reaction_id, Stoichiometry = -right_coefs[j]
            )
          }
          for (j in seq_along(left)) {
            cmpd_list[[length(cmpd_list)+1]] <- data.table(
              EC = ec, Compound = left[j], Role = "product",
              Confidence = confidence, Source = dir_source,
              Reaction_ID = reaction_id, Stoichiometry = left_coefs[j]
            )
          }
        }
      }
    }
  }
  
  rbindlist(cmpd_list, fill = TRUE)
}
