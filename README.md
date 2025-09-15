## Derive the EMM matrix
### source
```r
source("./src/build_cmpd_ec_role_table.R")
```
### main developer
ebudin
### parameters
- **ECs** - is a vector of unique EC numbers in the sample of interest
- **brenda_tbl** - to be downloaded from Brenda db or using BrendaDb library
- **kegg_compounds_df_exp** - a data table with kegg compounds and glycans and synonyms
- **kegg_rxn_dt** - prepared table of kegg reactions
- **pathway_prior_dt** - pathway reaction map formula
- **verbose = TRUE** - if information needed

### example

```r
### build the cmpd_ko_role_table ###
library(httr)
library(xml2)
library(KEGGREST)


load("./Data/KeggReactions.rda")
load("./Data/brenda_tbl.rdata")
load("./Data/kegg_rxn_dt.rdata")

load("./Data/kgml_prior_dt.rdata")

# a toy input
ECs_missing<-c("2.7.1.36","2.7.1.185","4.1.1.3")

cmpd_ko_role_table_list <- list()
for (i in ECs_missing) {
    
  result <- tryCatch({
    build_cmpd_ec_role_table(
      ECs = i,
      brenda_tbl = brenda_tbl,
      kegg_compounds_df_exp = kegg_compounds_df_exp,
      kegg_rxn_dt = kegg_rxn_dt,
      pathway_prior_dt = kgml_prior_dt,
      verbose = TRUE
    )
  }, error = function(e) {
    message("Error in batch ", i, ": ", conditionMessage(e))
    return(NULL)
  })
  
  cmpd_ko_role_table_list[[i]] <- result
  
}

cmpd_ko_role_table_combined <- rbindlist(cmpd_ko_role_table_list, fill = TRUE)

save(cmpd_ko_role_table_combined, file="cmpd_ko_role_table_combined_version_with_pathways.rdata")
tail(cmpd_ko_role_table_combined)
#          EC Compound      Role Confidence                 Source Reaction_ID
#      <char>   <char>    <char>     <char>                 <char>      <char>
#1:  2.7.1.36   C00008   product       high kegg_enzyme & kegg_rxn      R02245
#2:  2.7.1.36   C01107   product       high kegg_enzyme & kegg_rxn      R02245
#3: 2.7.1.185   C00418 substrate       high kegg_enzyme & kegg_rxn      R10779
#4: 2.7.1.185   C00002 substrate       high kegg_enzyme & kegg_rxn      R10779
#5: 2.7.1.185   C20847   product       high kegg_enzyme & kegg_rxn      R10779
#6: 2.7.1.185   C00008   product       high kegg_enzyme & kegg_rxn      R10779
#   Stoichiometry
#           <num>
#1:             1
#2:             1
#3:            -1
#4:            -1
#5:             1
#6:             1
```

## Derive the S matrix
### source
```r
source("./src/build_metabPRMTsco_spe_Smatrix.R")
```
### main developer
persicomaria

### parameters

### example
