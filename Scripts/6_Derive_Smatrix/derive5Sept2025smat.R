setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
load("./DataRR/kosbyspe_25816_331.rda")
load("./DataRR/ko_cmpd_matrix_with_pathways-5-9-2025.rdata")#load("./DataRR/newEMM.rda")
dim(ko_cmpd_matrix)
# 8-9-25 [1] 6893 6392 #20-8-2025  [1] 5698 5357 [1] 28 July 2025 7934 7136
ko_cmpd_matrix[1:5,1:5]
# 8-9-25
#  ko_cmpd_matrix[1:5,1:5]
#C00001 C00002 C00003 C00004 C00005
#K00001     -1      0    -18     18      0
#K00002      0      0      0      0      7
#K00003      0      0     -1      1      1
#K00004      0      0     -2      2      0
#K00005      0      0     -3      3      0

# 20-8
#        C00001 C00002 C00003 C00004 C00005
#K00001      0      0     -2      2      0
#K00002      0      0      0      0      1
#K00003      0      0     -1      1      1
#K00004      0      0     -2      2      0
#K00005      0      0     -1      1      0

max(ko_cmpd_matrix)
# 8-9-25 58 #20-8-2025-> 97 # 40

summary(ko_cmpd_matrix)[1:6,1:5]
#    C00001              C00002             C00003             C00004             C00005        
#Min.   :-33.00000   Min.   :-33.0000   Min.   :-25.0000   Min.   :-12.0000   Min.   :-45.0000  
#1st Qu.: -1.00000   1st Qu.:  0.0000   1st Qu.:  0.0000   1st Qu.:  0.0000   1st Qu.:  0.0000  
#Median :  0.00000   Median :  0.0000   Median :  0.0000   Median :  0.0000   Median :  0.0000  
#Mean   : -0.08893   Mean   : -0.3184   Mean   : -0.1425   Mean   :  0.1368   Mean   : -0.1087  
#3rd Qu.:  0.00000   3rd Qu.:  0.0000   3rd Qu.:  0.0000   3rd Qu.:  0.0000   3rd Qu.:  0.0000  
#Max.   : 58.00000   Max.   :  4.0000   Max.   : 12.0000   Max.   : 25.0000   Max.   : 17.0000 

sumCoefInAllkos=colSums(ko_cmpd_matrix)
length(which(sumCoefInAllkos > 30))
#8-9-25 [1] 61
#20-8-2025-> [1] 366
#28 July 2025-> 39: number of metabolites that are at left side of reaction equation and that associated with more than 30 kos 
length(which(sumCoefInAllkos < -30))
#8-9-25 74
#20-8-2025 #[1] 43: number of metabolites that are at right side of reaction equation and that are associated with more than 30 kos
length(which(sumCoefInAllkos < -10))
#8-9-25 175

# what if I filter them out as recommended in some publications?
ko_cmpd_matrix.filteredOutCurrencyMetab<-ko_cmpd_matrix[,-c(which(sumCoefInAllkos > 30),which(sumCoefInAllkos < -30) ) ]
dim(ko_cmpd_matrix.filteredOutCurrencyMetab)
summary(ko_cmpd_matrix.filteredOutCurrencyMetab)[1:6,1:5]
#  C00012              C00016               C00018               C00028               C00030          
#Min.   :0.0000000   Min.   :-2.0000000   Min.   :-1.0000000   Min.   :-4.0000000   Min.   :-1.000e+01  
#1st Qu.:0.0000000   1st Qu.: 0.0000000   1st Qu.: 0.0000000   1st Qu.: 0.0000000   1st Qu.: 0.000e+00  
#Median :0.0000000   Median : 0.0000000   Median : 0.0000000   Median : 0.0000000   Median : 0.000e+00  
#Mean   :0.0008705   Mean   : 0.0008704   Mean   : 0.0004352   Mean   :-0.0008704   Mean   : 7.254e-04  
#3rd Qu.:0.0000000   3rd Qu.: 0.0000000   3rd Qu.: 0.0000000   3rd Qu.: 0.0000000   3rd Qu.: 0.000e+00  
#Max.   :3.0000000   Max.   : 4.0000000   Max.   : 2.0000000   Max.   :10.0000000   Max.   : 4.000e+00 

#20-8-2025[1] 7934 7054
load("DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
CHEMnamsKEGGCMPD[colnames(ko_cmpd_matrix)[which(sumCoefInAllkos > 44)]]
############################### inspect kosbyspe #################################################
dim(kosbyspe)
#[1] 25816   331

kosbyspe[1:5,1:5]
#    1002367 1006003 1032069 1033732 1034346
#K00001       0       0       0       0       0
#K00002       0       0       0       0       0
#K00003       0       0       1       0       1
#K00004       0       0       0       0       0
#K00005       0       1       0       0       0



############################### work on making the two matrices conform #################################################
shared_kos <- intersect(rownames(kosbyspe), rownames(ko_cmpd_matrix))
length(shared_kos)
#8-9-25 [1] 6662 [1] 7704
reduced_kosBYspe <- kosbyspe[shared_kos,]
dim(reduced_kosBYspe)
#8-9-25 [1] 6662  331 [1] 7704  331
reduced_EMM.mat <- ko_cmpd_matrix[shared_kos,]
dim(reduced_EMM.mat)
#8-9-25 [1] 6662 6392 [1] 7704 7136

reduced_EMM.mat[1:5,1:5]
#        C00001 C00002 C00003 C00004 C00005
#K00001     -1      0    -18     18      0
#K00002      0      0      0      0      7
#K00003      0      0     -1      1      1
#K00004      0      0     -2      2      0
#K00005      0      0     -3      3      0

#reduced_EMM.mat2 <- ko_cmpd_matrix[shared_kos,-c(which(sumCoefInAllkos > 30),which(sumCoefInAllkos < -30))]
#dim(reduced_EMM.mat2)
#[1] 7704 7054
#reduced_EMM.mat2[1:5,1:5]


###########################################################################################################################
####################################### 0 1 transformation of kosBYspe ####################################################
###########################################################################################################################
head(reduced_kosBYspe)
max(reduced_kosBYspe)
normalized=(reduced_kosBYspe >=1)+0
View(normalized)

###########################################################################################################################
####################################### Get the S matrix by matrix mult ####################################################
###########################################################################################################################
#S.matrix <- as.matrix(reduced_EMM.mat) %*% as.matrix(reduced_kosBYspe)
S.matrix <- as.matrix(t(reduced_EMM.mat))  %*%  as.matrix(normalized)# reduced_kosBYspe
dim(S.matrix)
#8-9-25[1] 6392  331
save(S.matrix,file="./DataRR/new_Smatrix5Sept2025AllMetabolitesNoFilter.rda")

length(which(rowSums(S.matrix) != 0))
length(which(colSums(S.matrix) != 0))
Smatrix.cleaned <- S.matrix[rowSums(S.matrix) != 0, colSums(S.matrix) != 0]
cat("dim cleaned Smat", dim(Smatrix.cleaned), "\n")
#8-9-25 dim cleaned Smat 3497 327 dim S matrix cleaned 2757 327
save(Smatrix.cleaned,file="./DataRR/new_Smatrix5Sept2025_3497_327.rda")
Smatrix.cleaned[1:5,1:5]
max(Smatrix.cleaned)#8-9-25 272
min(Smatrix.cleaned)#8-9-25 -512


###########################################################################################################################
####################################### Get the S matrix by matrix mult with EMM without currency metabolites ####################################################
###########################################################################################################################


low_currency_metabolites=c("C00001" ,"C00002" ,"C00008" ,"C00080" ,"C00009" ,"C00007" ,"C00013" ,"C00003" ,"C00004" ,"C00005" ,"C00006" ,"C00011" ,"C00010" ,"C00017" ,"C00562" ,"C00020" ,"C03024" ,"C03161" ,"C00585" ,"C01167" ,"C00615" ,"C00028" ,"C00030" ,"C00015" ,"C00044" ,"C00282" ,"C00035")
CHEMnamsKEGGCMPD[low_currency_metabolites]
length(low_currency_metabolites)
save(low_currency_metabolites,file="./DataRR/low_currency_metabolites.rda")


toBeRemoved<-which(rownames(Smatrix.cleaned) %in% low_currency_metabolites)
Smatrix.cleaned.lowCurrmetabFilteredOut<-Smatrix.cleaned[-toBeRemoved,]
dim(Smatrix.cleaned.lowCurrmetabFilteredOut)
#8-9-25 [1] 3470  327

###########################################################################################################################
####################################### Get the S matrix by without species duplication ####################################################
###########################################################################################################################

# let's check if the final Smatrix does include the extras we want in the reverse B experiment (final extras selection has been discussed and decided 20-6-25)
load("DataRR/probiotics.10.rda")
load("DataRR/segata2019_16fusobact_total23.rda")
load("DataRR/tanoue15immuneboosterbacteria.rda")
length(intersect(probiotics,colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)))
#[1] 10
length(intersect(tanoue15immuneboosterbacteria,colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)))
#[1] 8
length(setdiff(tanoue15immuneboosterbacteria,colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)))
#[1] 7
length(setdiff(extras_exp1_b_reverse,colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)))
#[1] 0
length(intersect(extras_exp1_b_reverse,colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)))
#[1] 23

which(duplicated(colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)))
# [1] 306 309 316 321 322 325 326

colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)[which(duplicated(colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)))]
#[1] "1123263" "411465"  "469606"  "469618"  "469621"  "562982"  "596315" 
load("DataRR/newNAMSnewNAMSinv.rda")
newNAMS[colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)[which(duplicated(colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)))]]

which(colnames(Smatrix.cleaned.lowCurrmetabFilteredOut) %in% colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)[which(duplicated(colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)))] )
#  [1]  26  92 135 139 140 186 200 306 309 316 321 322 325 326
# I will delete the first seven because older in computations compare to the species in col 306 309 316 321 322 325 326 
del<-which(colnames(Smatrix.cleaned.lowCurrmetabFilteredOut) %in% colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)[which(duplicated(colnames(Smatrix.cleaned.lowCurrmetabFilteredOut)))] )[1:7]
SMAT2025nodupl<-Smatrix.cleaned.lowCurrmetabFilteredOut[,-del]
dim(SMAT2025nodupl)
#8-9-25 3470 320 #2757  320
dim(Smatrix.cleaned.lowCurrmetabFilteredOut)
#8-9-25 3470 327 [1] 2757  327
save(SMAT2025nodupl,file="./DataRR/newSmatrix5Sept2025nodupl.rda")

#################################### old stuff ##########################################################################

# let's have a look at col 1
x<-ko_cmpd_matrix[,1]
negsums<-sum(x[x < 0])
possums<-sum(x[x > 0])

negkos <- which(ko_cmpd_matrix[,1 ] < 0)
poskos <- which(ko_cmpd_matrix[,1 ] > 0)

x[negkos] <- x[negkos]/ abs(negsums)
x[poskos] <- x[poskos]/ possums

summary(x)
#  Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#-0.018198  0.000000  0.000000  0.000000  0.000000  0.009169 
summary(ko_cmpd_matrix[,1])
#  Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#-40.0000   0.0000   0.0000  -0.0571   0.0000  16.0000 
