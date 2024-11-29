setwd("~/deconvolve_newgithub/SMATaa/")


library("taxonomizr")
getDescendants(207598,"/media/maria/T7\ Shield/accessionTaxa.sql",'genus')
getDescendants(592010,"/media/maria/T7\ Shield/accessionTaxa.sql",'strain')
getDescendants(562,"/media/maria/T7\ Shield/accessionTaxa.sql",'strain')
taxaId<-getId('Escherichia coli O119:H4 str. 03-3458',"/media/maria/T7\ Shield/accessionTaxa.sql")
taxaId


library(readxl)

extras_target_QSexperiment26April2024 <- read_xlsx(path = "./newtargetCommunity.xlsx")
View(extras_target_QSexperiment26April2024)
extras_target_QSexperiment26April2024.df <- as.data.frame(extras_target_QSexperiment26April2024)
extras_target_QSexperiment26April2024.vec=extras_target_QSexperiment26April2024.df[,1]
target_QSexperiment26April2024.vec=gsub("_", " ", extras_target_QSexperiment26April2024.vec)
head(target_QSexperiment26April2024.vec)
taxaids.vec=c()
#names()
for(scinam in target_QSexperiment26April2024.vec){
  
  taxaids.vec[scinam]<-getId(scinam,"/media/maria/T7\ Shield/accessionTaxa.sql")
  
}
taxaids.vec
length(taxaids.vec)

extras_df <- read_xlsx(path = "./new.extras_simple.xlsx")
extras_df <- as.data.frame(extras_df  )
extras.vec=extras_df[,5]
head(extras.vec)
length(extras.vec)
# 21
taxaids.2.vec=c()
#names()
for(scinam in extras.vec){
 
  taxaids.2.vec[scinam]<-getId(,"/media/maria/T7\ Shield/accessionTaxa.sql")
  
}
length(which(is.na(taxaids.vec))) # new tanoue 11 + 4 of reinforcement
# 4
length(which(is.na(taxaids.2.vec))) # they were supposed to be 21
#10