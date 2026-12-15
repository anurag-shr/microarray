## =====================================================================
## Microarray Data Analysis | Finding DEGs (Part 10 of 10)
## Science For Everyone - transcribed from the RStudio screen in the video
## Dataset in the video: E-MEXP-3756 (Palmieri, colorectal cancer vs normal)
##
## NOTE: The script in the video starts at line 88. Lines 1-87 (reading
## .CEL files, RMA normalization, filtering, probe annotation) were built
## in the earlier parts of the series. This part expects these objects to
## already exist:
##   palmieri_final : filtered, normalized, annotated ExpressionSet
##                    (fData must contain a SYMBOL column)
## =====================================================================

## Packages used in this part (loaded earlier in the series)
library(Biobase)
library(stringr)
library(limma)
library(EnhancedVolcano)

## ---- line 88 onward, as shown in the video ----

Biobase::pData(palmieri_final)

write.csv(palmieri_final, "palmieri_final11.csv")

#################################### TILL LINEAR MODEL ####################################

### Setting Data for LINEAR MODELS and CONTRASTS ###

individual <-
  as.character(Biobase::pData(palmieri_final)$Factor.Value.disease.)

disease <- str_replace_all(Biobase::pData(palmieri_final)$Factor.Value.disease.,
                           " ", "_")

disease <- ifelse(str_detect(Biobase::pData(palmieri_final)$disease,
                             "normal"), "normal", "gastric carcinoma")

design_palmieri <- model.matrix(~ 0 + disease)

colnames(design_palmieri)[1:2] <- c("GC", "Normal")

rownames(design_palmieri) <- individual

write.csv(design_palmieri, "design matrix.csv")

### Contrasts and hypotheses tests ###

fit <- lmFit(design_palmieri)

### REMEMBER !!! ### While taking Contrast, you should place first those SAMPLES ###
### in which you want to see Differentially Expressed Genes ###

contrast_matrix <- makeContrasts('GC-Normal', levels = design_palmieri)

### Building LINEAR MODELS Considering CONTRAST Design ###

palmieri_fit <- eBayes(contrasts.fit(lmFit(palmieri_final, design_palmieri), contrast_matrix))

### Extracting Final Results ###

table <- topTable(palmieri_fit, number = Inf)

write.csv(table, "top_table_final.csv")

### Excluding Genes with NO symbols ###

table <- subset(table, !is.na(SYMBOL))

### MOST Significant Differentially Expressed Genes ###

DEG_Norm_DS <- subset(table, adj.P.Val < 0.05)

write.csv(DEG_Norm_DS, 'finalize_table.csv')

### Volcano Plot ###

EnhancedVolcano(table,
                
                lab = table$SYMBOL,
                
                x = "logFC",
                
                y = "P.Value",
                ylim = c(0, -log10(10e-12)),
                
                pCutoff = 0.05,
                
                FCcutoff = 0.5,
                
                title = "Healthy vs Colorectal cancer")

volcano_names <- ifelse(abs(palmieri_fit$coefficients) >= 0.5,
                        palmieri_fit$genes$SYMBOL, NA)
