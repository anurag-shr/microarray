# Set the working directory
setwd("/Users/HP/OneDrive/Desktop/microarray")
getwd()

# Setting the file path to the raw data file
raw_data_dir <- "/Users/HP/OneDrive/Desktop/microarray/E-GEOD-19826"

# Loading the sdrf file
sdrf_location <- file.path(raw_data_dir, "E-GEOD-19826.sdrf.txt")
SDRF <- read.delim(sdrf_location, header = TRUE, stringsAsFactors = FALSE)
rownames(SDRF) <- SDRF$Array.Data.File
