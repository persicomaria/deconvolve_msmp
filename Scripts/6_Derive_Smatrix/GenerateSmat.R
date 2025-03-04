#run MultiplySpeByKOsWithEMMmatrix.R
#################################################### r script MultiplySpeByKOsWithEMMmatrix.R ##############################
#load("genomic_network_2020-10-22_19:13.rda")
# you have the EMM matrix loaded in the R environment
# remember that
#EMM.mat=genomic_network[[1]]
# just a check
dim(EMM.mat)
# this has been derived in step 4 , do you have it? If not yet, load it in R env. ! 
speBYkos.tmp=read.csv("./KOsBySPE.mat",sep="\t",header=T)

speBYkos.df=speBYkos.tmp[,-1]
rownames(speBYkos.df)<-speBYkos.tmp[,1]
kosBYspe= t(as.matrix(speBYkos.df))

#length(intersect(rownames(kosBYspe),colnames(genomic_network[[1]])))

reduced_kosBYspe=kosBYspe[intersect(rownames(kosBYspe),colnames(genomic_network[[1]])),]
#kosBYspe[1:11,1:11]

reduced_EMM.mat=EMM.mat[,intersect(rownames(kosBYspe),colnames(genomic_network[[1]]))]
dim(reduced_EMM.mat)
S.matrix=as.matrix(reduced_EMM.mat) %*% as.matrix(reduced_kosBYspe)
dim(S.matrix)

write.table(S.matrix,sep="\t",row.names=T,col.names=T,file="SmatrixAtStrainsLevelResolutionToBeCleaned.csv")
which(colSums(S.matrix)==0)
S.matrixDelZeros=S.matrix[,-which(colSums(S.matrix)==0)]

write.table(S.matrixDelZeros,sep="\t",row.names=T,col.names=T,file="SmatrixAtStrainsLevelResolutionColZerosDel.csv")

dim(S.matrix)
S.matrix[which(rowSums(S.matrix)==0),]
dim(S.matrixDelZeros)
Smatrix.cleaned=S.matrixDelZeros[-which(rowSums(S.matrixDelZeros)==0),]
dim(Smatrix.cleaned)
write.table(Smatrix.cleaned,sep="\t",row.names=T,col.names=T,file="SmatrixAtStrainsLevelResolution.csv")
#################################################################################################################
# done!!! now you should have SmatrixAtStrainsLevelResolution.cleaned.csv in KOsCounts dir
