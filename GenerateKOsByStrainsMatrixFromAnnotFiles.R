setwd("~/deconvolve_github_persicomaria/SMAT/microbeAnnotatorOutput/")

library(hash)
txt_files <- list.files(pattern = "\\.annot$")
# Create an empty hash table
H <- hash()
infoNCBItxnID_values <- c()



for(TXT in txt_files){
  
  filename_parts <- strsplit(TXT, "\\.")[[1]] 
  
  infoNCBItxnID <- filename_parts[2]
  
  # Add infoNCBItxnID to the vector of unique values, if it's not already present
  if (!(infoNCBItxnID %in% infoNCBItxnID_values)) {
    infoNCBItxnID_values <- c(infoNCBItxnID_values, infoNCBItxnID)
  } 
  # Create an empty hash table
  h <- hash()
  df=read.table(TXT, header=TRUE, sep="\t", fill=TRUE, stringsAsFactors=FALSE, quote = "\"", na.strings = c("", "NA"))
  
  # Iterate over the rows of the data frame
  for (i in 1:nrow(df)) {
    cat(i,"\n")
    if(i==1){next;}
   
    if(is.na( df[i, 4])){next;}
    key=df[i, 4]
    # Check if the key is not NA and starts with a capital "K"
    if (!is.na(key) && substr(key, 1, 1) == "K") {
      # If the key is already in the hash table, increment the count
      if (has.key(key, h)) {
        h[[key]] <- h[[key]] + 1
      } else {
        # If the key is not in the hash table, initialize the count to 1
        h[[key]] <- 1
      }
     
    }
  }
  
  
for(kokey in keys(h)){
 
  
  superkey <- paste(infoNCBItxnID, kokey, sep="_")  # Incorporate infoNCBItxnID into the key
  cat(superkey,"\n")
  H[[superkey]] <-  h[[kokey]] 
  
}

}
save(H,file="dbmLikeHash.rda")
H[[superkey]]

my_vector<-keys(H)
# Extracting the part starting from "K"
modified_vector <- sub(".*_(K.*)", "\\1", my_vector)

key_vector<-unique(modified_vector)
# Print the modified vector
head(key_vector)


matrix_data <- matrix(0, nrow = length(key_vector), ncol = length(infoNCBItxnID_values),
                      dimnames = list(key_vector, infoNCBItxnID_values))

# Fill the matrix with counts from hash tables
for (i in 1:length(infoNCBItxnID_values)) {
  cat(i,"\n")

  for (j in 1:length(key_vector)) {
    key <-paste(infoNCBItxnID_values[i], key_vector[j], sep="_")
    cat(key,"\n")
    
    if (has.key(key, H)) {
     # print(H[[key]],"\n")
      matrix_data[ key_vector[j], infoNCBItxnID_values[i]] <- H[[key]]
    }
  }
}

# Print the matrix (if needed)
print(matrix_data)

# Write the matrix to a file (if needed)
# write.table(matrix_data, file = "output_matrix.txt", sep = "\t", quote = FALSE)
