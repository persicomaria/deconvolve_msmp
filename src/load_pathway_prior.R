#library(data.table)
#library(stringr)
# helper: extract C/G IDs from one side string
.extract_cg_ids <- function(side_str) {
if (is.na(side_str) || !nzchar(side_str)) return(character())
unique(stringr::str_extract_all(side_str, "(?:C|G)\\d{5}")[[1]])
}

# helper: detect direction and split equation
.split_equation <- function(eq) {
if (grepl("\\s<=>\\s", eq)) {
parts <- strsplit(eq, "\\s<=>\\s", perl = TRUE)[[1]]
list(dir = "reversible", left = parts[1], right = parts[2])
} else if (grepl("\\s=>\\s", eq)) {
parts <- strsplit(eq, "\\s=>\\s", perl = TRUE)[[1]]
list(dir = "forward", left = parts[1], right = parts[2])
} else {
list(dir = "unknown", left = NA_character_, right = NA_character_)
}
}

#' Load KEGG KGML-derived pathway direction priors
#' @param file path to `reaction_mapformula.lst`
#'        lines like: R00005: 00220: C01010 => C00011
#' @param long if TRUE, returns long tidy table with one row per compound role
#' @return data.table
load_pathway_prior <- function(file, long = FALSE) {
  # Read as raw lines then parse, to be tolerant to spacing
  raw <- readLines(file, warn = FALSE)
  # Drop empties
  raw <- raw[nzchar(trimws(raw))]
  # Split into three fields by the two colons
  # safer parse than fread with ":" because equations also contain ":" in names sometimes
  parsed <- t(vapply(strsplit(raw, ":", fixed = TRUE), function(x) {
    # Expect at least 3 fields: Rxxxx, pathway, equation
    c(Reaction_ID = trimws(x[1]),
      Pathway_ID  = trimws(x[2]),
      Equation    = trimws(paste(x[-c(1,2)], collapse = ":")))
  }, FUN.VALUE = c(Reaction_ID = "", Pathway_ID = "", Equation = "")))
  dt <- as.data.table(parsed)
  
  # Normalize IDs
  dt[, Reaction_ID := gsub("^R", "R", Reaction_ID)]  # keep as is
  dt[, Pathway_ID  := gsub("^0*", "", Pathway_ID)]   # strip leading zeros for convenience (optional)
  
  # Split equation and detect direction
  spl <- lapply(dt$Equation, .split_equation)
  dt[, Direction := vapply(spl, `[[`, "", "dir")]
  dt[, Left_Str  := vapply(spl, `[[`, "", "left")]
  dt[, Right_Str := vapply(spl, `[[`, "", "right")]
  
  # Extract C/G IDs into list columns (no sorting by these!)
  dt[, Left_Compounds  := lapply(Left_Str,  .extract_cg_ids)]
  dt[, Right_Compounds := lapply(Right_Str, .extract_cg_ids)]
  
  # You can safely order by scalar columns only
  setorder(dt, Reaction_ID, Pathway_ID, Direction)
  
  if (!long) return(dt)
  
  # Long tidy form: one row per side/compound with stoichiometry sign (+1/-1 for forward)
  # For reversible, we keep Role = both ways at +1/-1 in two rows each.
  long_list <- list()
  for (i in seq_len(nrow(dt))) {
    rid <- dt$Reaction_ID[i]
    pid <- dt$Pathway_ID[i]
    dir <- dt$Direction[i]
    eqn <- dt$Equation[i]
    L   <- dt$Left_Compounds[[i]]
    R   <- dt$Right_Compounds[[i]]
    
    if (length(L)) {
      long_list[[length(long_list)+1]] <- data.table(
        Reaction_ID = rid, Pathway_ID = pid, Direction = dir, Equation = eqn,
        Role = "substrate", Compound = L, Stoich_Sign = -1L
      )
    }
    if (length(R)) {
      long_list[[length(long_list)+1]] <- data.table(
        Reaction_ID = rid, Pathway_ID = pid, Direction = dir, Equation = eqn,
        Role = "product", Compound = R, Stoich_Sign = 1L
      )
    }
    if (identical(dir, "reversible")) {
      # also add reversed interpretation (optional; comment out if you don’t want it)
      if (length(R)) {
        long_list[[length(long_list)+1]] <- data.table(
          Reaction_ID = rid, Pathway_ID = pid, Direction = "reversible",
          Equation = eqn, Role = "substrate_rev", Compound = R, Stoich_Sign = -1L
        )
      }
      if (length(L)) {
        long_list[[length(long_list)+1]] <- data.table(
          Reaction_ID = rid, Pathway_ID = pid, Direction = "reversible",
          Equation = eqn, Role = "product_rev", Compound = L, Stoich_Sign = 1L
        )
      }
    }
  }
  out <- rbindlist(long_list, use.names = TRUE, fill = TRUE)
  setorder(out, Reaction_ID, Pathway_ID, Role, Compound)
  out
}
