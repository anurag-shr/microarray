# RMA calibration of the data (Quantile normalization)

palmieri_eset_norm <- oligo::rma(raw_data)


# PCA plot of the normalized data

exp_palmieri <- Biobase::exprs(palmieri_eset_norm)

PCA <- prcomp(t(exp_palmieri), scale = FALSE)

percentvar <- round(100 * PCA$sdev^2 / sum(PCA$sdev^2), 1)

sd_ratio <- sqrt(percentvar[2] / percentvar[1])

dataGG <- data.frame(PC1 = PCA$x[,1], PC2 = PCA$x[,2],
                     phenotype = 
                       Biobase::pData(palmieri_eset_norm)$disease)

ggplot(dataGG, aes(PC1, PC2, shape = phenotype, colour = phenotype)) +
  geom_point(size = 2) +
  ggtitle("PCA plot of the log-transformed raw expression data") +
  xlab(paste0("PC1, VarExp: ", percentvar[1], "%")) +
  ylab(paste0("PC2, VarExp: ", percentvar[2], "%")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  coord_fixed(ratio = sd_ratio) +
  scale_shape_manual(values = c(4, 15)) +        # add a value per extra group
  scale_color_manual(values = c("red", "blue"))  # add a colour per extra group



# Box plot for Normalized Data 
oligo::boxplot(palmieri_eset_norm, target = "core",
               las = 2,
               main = "Boxplot of log2-intensities for the normalized data")
