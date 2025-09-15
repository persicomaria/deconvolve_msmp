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
## Usage
```r
```
# How to derive data structure kegg_compounds_df_exp

# How to derive data structure kegg_rxn_dt

# How to derive data structure kgml_prior_dt
library(data.table)
source("./load_pathway_prior.R")
kgml_prior_dt <- load_pathway_prior("./data/reaction_mapformula.lst")

setkey(kgml_prior_dt, Reaction_ID)

##
