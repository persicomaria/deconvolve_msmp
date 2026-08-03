# How to derive data structure brenda_tbl

## Downloading the data

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("brendaDb", dependencies=TRUE)
# Getting brenda database
library(brendaDb)
# --- HOTFIX for collect(Inf) compatibility ---------------------------
hotfix_collect_inf <- function() {
if (!requireNamespace("dplyr", quietly = TRUE) ||
!requireNamespace("dbplyr", quietly = TRUE)) {
stop("Please install dplyr and dbplyr first.")
}
# Replace the dplyr S3 method so unnamed 'Inf' is treated as n = Inf
fun <- function(x, n = Inf, ...) dbplyr:::collect.tbl_sql(x, n = n, ...)
registerS3method("collect", "tbl_sql", fun, envir = asNamespace("dplyr"))
message("Hotfix installed: dplyr::collect.tbl_sql now accepts 'n = Inf'.")
}
hotfix_collect_inf()
tmp <- DownloadBrenda() #downloads brenda into a file
tmp
#[1] "~/.cache/brendaDb/brenda_download.txt"

brenda_tbl <- ReadBrenda(tmp)
#Reading BRENDA text file...
#Converting text into a list. This might take a while...
#Converting list to tibble and removing duplicated entries...
#If you're going to use this data again, consider saving this table using data.table::fwrite().

str(brenda_tbl)
#tibble [145,806 × 3] (S3: tbl_df/tbl/data.frame)
# $ ID         : chr [1:145806] "1.1.1.1" "1.1.1.1" "1.1.1.1" "1.1.1.1" ...
# $ field      : chr [1:145806] "PROTEIN" "RECOMMENDED_NAME" "SYSTEMATIC_NAME" "SYNONYMS" ...
# $ description: chr [1:145806] "PR\t#1# Gallus gallus   <44>\nPR\t#2# Cricetulus griseus   <1>\nPR\t#3# Vicia #faba   <4>\nPR\t#4# Drosophila me"| __truncated__ "RN\talcohol dehydrogenase\n" "SN\talcohol:NAD+ #oxidoreductase\n" "SY\t aldehyde reductase\nSY\t dehydrogenase, alcohol\nSY\t alcohol dehydrogenase #(NAD)\nSY\t aliphatic alcohol "| __truncated__ ...

save(brenda_tbl, file="brenda_tbl.rdata")

```

# How to derive data structure kegg_compounds_df_exp
```r


# Load required libraries
library(data.table)
#library(brendaDb)
library(KEGGREST)
library(stringr)

get_kegg_compound_table<-function() {
  compound_list1 <- keggList("compound")  # cpd:C00001 → "ATP"
  compound_list2 <- keggList("glycan")
  compound_dt <- data.table(
    compound_id = c(names(compound_list1),names(compound_list2)),
    name = c(tolower(trimws(unname(compound_list1))),tolower(trimws(unname(compound_list2))))
  )
  return(compound_dt)
}


expand_kegg_compound_synonyms <- function(kegg_compounds_df) {
  library(data.table)
  compound_dt <- as.data.table(kegg_compounds_df)
  compound_dt[, synonym := strsplit(name, ";\\s*")]
  compound_dt <- compound_dt[, .(synonym = unlist(synonym)), by = compound_id]
  compound_dt[, norm_synonym := tolower(gsub("[^a-zA-Z0-9]", "", synonym))]
  return(compound_dt)
}

### assembling important data structures to perform the analysis ###
#kegg_cmpds <- get_kegg_compound_table()
#save(kegg_cmpds, file="kegg_cmpds.rdata")
load(file="kegg_cmpds.rdata")


kegg_compounds_df_exp<-expand_kegg_compound_synonyms(kegg_cmpds)
#save(kegg_compounds_df_exp, file="kegg_compounds_df_exp.rdata")
```


# How to derive data structure kegg_rxn_dt

```r
load("./data/KeggReactions.rda")
library("stringr")

source("./src/derive_kegg_rxn_dt.R")
colnames(kegg_rxn_dt)
#[1] "EC"                 "Reaction_ID"        "Equation"          
#[4] "Is_Unidirectional"  "Left_Compounds"     "Left_Coefficients" 
#[7] "Right_Compounds"    "Right_Coefficients"

dim(kegg_rxn_dt)
#[1] 12115     8
head(kegg_rxn_dt)
#       EC Reaction_ID
#     <char>      <char>
#1: 3.6.1.10      R00001
#2: 1.18.6.1      R00002
#3:  3.6.1.1      R00004
#4: 3.5.1.54      R00005
#5:  2.2.1.6      R00006
#6: 4.1.3.17      R00008
 #                                                                          Equation
#                                                                             <char>
#1:                                               C00404 + n C00001 <=> (n+1) C02174
#2: 16 C00002 + 16 C00001 + 8 C00138 <=> 8 C05359 + 16 C00009 + 16 C00008 + 8 C00139
#3:                                                     C00013 + C00001 <=> 2 C00009
#4:                                          C01010 + C00001 <=> 2 C00011 + 2 C00014
#5:                                                     C00900 + C00011 <=> 2 C00022
#6:                                                              C06033 <=> 2 C00022
#   Is_Unidirectional       Left_Compounds Left_Coefficients
#              <lgcl>               <list>            <list>
#1:             FALSE               C00404                 1
#2:             FALSE C00002,C00001,C00138          16,16, 8
#3:             FALSE        C00013,C00001               1,1
#4:             FALSE        C01010,C00001               1,1
#5:             FALSE        C00900,C00011               1,1
#6:             FALSE               C06033                 1
#               Right_Compounds Right_Coefficients
#                        <list>             <list>
#1:                   <list[0]>          <list[0]>
#2: C05359,C00009,C00008,C00139         8,16,16, 8
#3:                      C00009                  2
#4:               C00011,C00014                2,2
#5:                      C00022                  2
#6:                      C00022                  2


```

# How to derive data structure kgml_prior_dt

```r
load("./data/reaction_mapformula.lst")
library(data.table)

source("./load_pathway_prior.R")
kgml_prior_dt <- load_pathway_prior("./data/reaction_mapformula.lst")

setkey(kgml_prior_dt, Reaction_ID)
str(kgml_prior_dt)
#Classes ‘data.table’ and 'data.frame':  16168 obs. of  8 variables:
# $ Reaction_ID    : chr  "R00005" "R00005" "R00005" "R00005" ...
# $ Pathway_ID     : chr  "1100" "1110" "1120" "220" ...
# $ Equation       : chr  "C01010 <=> C00011" "C01010 <=> C00011" "C01010 <=> C00011" "C01010 => C00011" ...
# $ Direction      : chr  "reversible" "reversible" "reversible" "forward" ...
# $ Left_Str       : chr  "C01010" "C01010" "C01010" "C01010" ...
# $ Right_Str      : chr  "C00011" "C00011" "C00011" "C00011" ...
# $ Left_Compounds :List of 16168
#  ..$ : chr "C01010"
#  ..$ : chr "C01010"
#  ..$ : chr "C01010"
#  ..$ : chr "C01010"
#  ..$ : chr "C01010"
#  ..$ : chr "C06033"
#  ..$ : chr "C06033"
#  ..$ : chr "C06033"
#  ..$ : chr "C00022"
#  ..$ : chr "C00027"
#....
#$ Right_Compounds:List of 16168
#  ..$ : chr "C00011"
#  ..$ : chr "C00011"
#  ..$ : chr "C00011"
#  ..$ : chr "C00011"
#  ..$ : chr "C00011"
#  ..$ : chr "C00022"
#  ..$ : chr "C00022"
#  ..$ : chr "C00022"
#  ..$ : chr "C06033"
#  ..$ : chr "C00007"
#  ..$ : chr "C00007"
#  ..$ : chr "C00031"
#...
# ..$ : chr  "C04732" "C00255"
#  ..$ : chr "C05422"
#  ..$ : chr "C05422"
#  ..$ : chr "C05956"
#  ..$ : chr "C00427"
#  ..$ : chr "C02161"
#  ..$ : chr "C02161"
#  ..$ : chr  "C05324" "C00170"
#  ..$ : chr "C05324"
#  ..$ : chr  "C05324" "C00170"
# .. [list output truncated]
# - attr(*, ".internal.selfref")=<externalptr> 

```


