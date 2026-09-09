

setwd(ROOT_PROJECT)

load("data/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")

# aim: to map species level public data into strains level according to the strategy describe in 
# Citation
#Persico, M., De Canditis, D., & Budinska, E. (2026). microbiomeDeconvolution: reference-guided reconstruction of microbial communities towards a target metabolic potential. Zenodo. https://doi.org/10.5281/zenodo.22546032

Smat <- SMAT2025lowCurrencyMetabFilteredOut.nodupl #[,-which(colnames(SMAT2025lowCurrencyMetabFilteredOut.nodupl) %in% tanoue8)] 
colnamesWirbelCRC.df  <- read.table("data/ColnamesCRCWirbelDataset2019.csv", header = F)
colnamesWirbelCRC.vec <- colnamesWirbelCRC.df[,1]

colnamesWirbelH.df  <- read.table("data/ColnamesHealthyWirbelDataset2019.csv", header = F)
colnamesWirbelH.vec <- colnamesWirbelH.df[,1]

library(readxl)
library(dplyr)

excel_path <- "ROOT_PROJECT/data/wirbelCohort_strainsResolutionSent2MicrobeAnnotator_noDuplications.xlsx"
df_raw <- read_excel(excel_path, col_types = "text")
colnames(df_raw) <- trimws(colnames(df_raw))

key_col  <- "key_scientName_ncbiTXIDorUniprotProtIdUPO"
prov_col <- "idProvidedToMicrobeAnnotator"
alt_col  <- "alternativeIDsForMicrobeAnnotator"
c1_col   <- "comments"
c2_col   <- "comments 2"

# species name extracted once, reused for both cohorts
species.temp <- unlist(lapply(df_raw[[key_col]], function(x) strsplit(x, split = ";", fixed = TRUE)[[1]][1]))

## ---- CRC cohort ----

d.vec.referenceCRC <- matrix(0, dim(Smat)[1], length(colnamesWirbelCRC.vec))
listOfDataFramesCRC <- list()
reordered.listOfDataFramesCRC <- list()
listaUniverse <- vector()

for (i in seq_along(colnamesWirbelCRC.vec)) {
  cat(i, "\n")
  stringa <- colnamesWirbelCRC.vec[i]
  fn <- paste0("data/dir_relAbuInSingleFilePerSampleIDS_Wirbel19DS/", stringa, "_ToGenerateHashOfWeigth.csv")
  CRC.df.tmp <- read.table(fn, header = F, sep = " ")
  
  listOfDataFramesCRC[[i]] <- CRC.df.tmp
  rownames(listOfDataFramesCRC[[i]]) <- listOfDataFramesCRC[[i]]$V1
  
  positionsWithMatch <- which(species.temp %in% listOfDataFramesCRC[[i]]$V1)
  
  reordered.listOfDataFramesCRC[[i]] <- listOfDataFramesCRC[[i]][species.temp[positionsWithMatch], ]
  rownames(reordered.listOfDataFramesCRC[[i]]) <- df_raw[[prov_col]][positionsWithMatch]
  
  listaUniverse <- c(listaUniverse, rownames(reordered.listOfDataFramesCRC[[i]]))
  
  COMMON <- intersect(colnames(Smat), rownames(reordered.listOfDataFramesCRC[[i]]))
  d.vec.referenceCRC[, i] <- as.matrix(Smat[, COMMON]) %*%
    as.matrix(reordered.listOfDataFramesCRC[[i]][COMMON, 2])
}

## ---- Healthy cohort ----

d.vec.referenceH <- matrix(0, dim(Smat)[1], length(colnamesWirbelH.vec))
listOfDataFramesH <- list()
reordered.listOfDataFramesH <- list()

for (i in seq_along(colnamesWirbelH.vec)) {
  cat(i, "\n")
  stringa <- colnamesWirbelH.vec[i]
  fn <- paste0("data/dir_relAbuInSingleFilePerSampleIDS_Wirbel19DS/", stringa, "_ToGenerateHashOfWeigth.csv")
  H.df.tmp <- read.table(fn, header = F, sep = " ")
  
  listOfDataFramesH[[i]] <- H.df.tmp
  rownames(listOfDataFramesH[[i]]) <- listOfDataFramesH[[i]]$V1
  
  positionsWithMatch <- which(species.temp %in% listOfDataFramesH[[i]]$V1)
  
  reordered.listOfDataFramesH[[i]] <- listOfDataFramesH[[i]][species.temp[positionsWithMatch], ]
  rownames(reordered.listOfDataFramesH[[i]]) <- df_raw[[prov_col]][positionsWithMatch]
  
  listaUniverse <- c(listaUniverse, rownames(reordered.listOfDataFramesH[[i]]))
  
  COMMON <- intersect(colnames(Smat), rownames(reordered.listOfDataFramesH[[i]]))
  d.vec.referenceH[, i] <- as.matrix(Smat[, COMMON]) %*%
    as.matrix(reordered.listOfDataFramesH[[i]][COMMON, 2])
}

listaUniverse <- unique(listaUniverse) # 291

colnames(d.vec.referenceH) <- colnamesWirbelH.vec
rownames(d.vec.referenceH) <- rownames(Smat)

colnames(d.vec.referenceCRC) <- colnamesWirbelCRC.vec
rownames(d.vec.referenceCRC) <- rownames(Smat)

str(d.vec.referenceH)
str(d.vec.referenceCRC)

#fundamental data structure for deconvolution

save(reordered.listOfDataFramesH,reordered.listOfDataFramesCRC,file="reordered.listOfDataFramesBoth.rda")
