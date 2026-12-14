# Microarray QC (E-GEOD-19826) - tidyverse version
# dplyr/tidyr/tibble handle the table steps (SDRF, phenotype data, PCA data,
# boxplot data). Reading CEL files, the expression matrix and PCA stay in
# Bioconductor / base R, because dplyr works on data frames, not on
# ExpressionSets or matrices.

# ---- Setup -------------------------------------------------------------------
setwd("/Users/HP/OneDrive/Desktop/microarray")
raw_data_dir <- "/Users/HP/OneDrive/Desktop/microarray/E-GEOD-19826"

library(Biobase)
library(oligo)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)

# Setting the file path to the raw data file
raw_data_dir <- "/Users/HP/OneDrive/Desktop/microarray/E-GEOD-19826"

# ---- SDRF: read and keep only the columns you need -----------------------------
# Choosing the columns here (instead of trimming pData later) means the
# ExpressionSet only ever carries the annotation you use.
SDRF <- read.delim(file.path(raw_data_dir, "E-GEOD-19826.sdrf.txt"),
                   stringsAsFactors = FALSE) %>%
  select(Source.Name, Array.Data.File, FactorValue..disease.) %>%
  mutate(disease = factor(FactorValue..disease.)) %>%   # short, safe name
  select(-FactorValue..disease.)

# Check the conditions and sample counts
SDRF %>% count(disease)

# Bioconductor needs row names = CEL file names. dplyr/tibbles drop row names,
# so add them as the very last step and wrap the result as an AnnotatedDataFrame.
pheno <- SDRF %>%
  mutate(rn = Array.Data.File) %>%
  column_to_rownames("rn") %>%
  AnnotatedDataFrame()

# ---- Read CEL files (Bioconductor) -----------------------------------------------
raw_data <- oligo::read.celfiles(
  filenames = file.path(raw_data_dir, SDRF$Array.Data.File),
  phenoData = pheno,
  verbose   = FALSE
)

pData(raw_data) %>% as_tibble() %>% head()

# ---- Log2 expression matrix (base R) ------------------------------------------
exp_raw <- log2(exprs(raw_data))
exp_raw[1:5, 1:5]

# ---- Boxplot of raw log2 intensities ------------------------------------------
# Option A (quick, as before):
oligo::boxplot(raw_data, main = "Boxplot of log2-intensities for the raw data")

# Option B (tidyverse/ggplot2): reshape to long format. The full matrix has
# about 1.3 million probes x 27 arrays, so plot a random sample of probes to
# keep this fast.
set.seed(1)
box_df <- exp_raw[sample(nrow(exp_raw), 20000), ] %>%
  as.data.frame() %>%
  pivot_longer(everything(), names_to = "Array.Data.File",
               values_to = "log2_intensity") %>%
  left_join(SDRF, by = "Array.Data.File")

ggplot(box_df, aes(Array.Data.File, log2_intensity, fill = disease)) +
  geom_boxplot(outlier.size = 0.3) +
  labs(title = "Log2 intensities of raw data (20,000 random probes)",
       x = NULL, y = "log2 intensity") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6),
        plot.title  = element_text(hjust = 0.5))

# ---- PCA (base R) + tidy result tables ------------------------------------------
PCA_raw <- prcomp(t(exp_raw), scale. = FALSE)

var_tbl <- tibble(PC = paste0("PC", seq_along(PCA_raw$sdev)),
                  var = PCA_raw$sdev^2) %>%
  mutate(percentvar = round(100 * var / sum(var), 1))

percentvar <- var_tbl$percentvar
sd_ratio   <- sqrt(percentvar[2] / percentvar[1])

# Join PCA scores to the phenotype data by file name (safer than relying on
# the two tables being in the same row order)
dataGG <- PCA_raw$x %>%
  as.data.frame() %>%
  rownames_to_column("Array.Data.File") %>%
  select(Array.Data.File, PC1, PC2) %>%
  left_join(SDRF, by = "Array.Data.File")

stopifnot(!anyNA(dataGG$disease))   # fails loudly if any file didn't match

# ---- PCA plot ---------------------------------------------------------------------
ggplot(dataGG, aes(PC1, PC2, shape = disease, colour = disease)) +
  geom_point(size = 2) +
  ggtitle("PCA plot of the log-transformed raw expression data") +
  xlab(paste0("PC1, VarExp: ", percentvar[1], "%")) +
  ylab(paste0("PC2, VarExp: ", percentvar[2], "%")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  coord_fixed(ratio = sd_ratio) +
  scale_shape_manual(values = c(4, 15)) +        # add a value per extra group
  scale_color_manual(values = c("red", "blue"))  # add a colour per extra group
