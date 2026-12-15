## =====================================================================
## Sample-to-sample clustering heatmap with pheatmap
## Reconstructed from "Understanding HEATMAPS" (Science For Everyone,
## Microarray Data Analysis series, part 8), RStudio script lines 94-128.
##
## Assumes you already have (from the earlier parts of the workflow):
##   eset_norm : normalized ExpressionSet, e.g. eset_norm <- oligo::rma(raw_data)
## In the video these were called palmieri_eset_norm / exp_palmieri
## (dataset E-MEXP-3756, normal vs colorectal cancer, 60 samples).
## =====================================================================

# install.packages(c("pheatmap", "stringr", "RColorBrewer"))   # once
library(Biobase)
library(stringr)
library(pheatmap)
library(RColorBrewer)

## ---- 0. Point these at your own objects -----------------------------
eset_norm <- palmieri_eset_norm          # <- your normalized ExpressionSet
exp_mat   <- Biobase::exprs(eset_norm)   # probes x samples (log2 intensities)

# Column in pData() that holds the group labels. In ArrayExpress SDRF files
# it is usually "Factor.Value.disease." or "Factor.Value.disease.state.".
# Check with: colnames(pData(eset_norm)); table(pData(eset_norm)[[group_col]])
group_col <- "disease"

## ---- 1. Build the annotation (which sample belongs to which group) --
# Video version: anything containing "normal" -> "normal", else "colorectal cancer".
# Change the pattern and labels for your own groups (e.g. "gastric cancer").
disease_names <- ifelse(str_detect(pData(eset_norm)[[group_col]], "normal"),
                        "normal", "gastric carcinoma")

annotation_for_heatmap <- data.frame(disease = disease_names)
row.names(annotation_for_heatmap) <- row.names(pData(eset_norm))

## ---- 2. Sample-to-sample distance matrix ----------------------------
# t() puts samples in rows, so dist() compares samples, not genes.
# Manhattan distance = sum of absolute expression differences across all probes.
dists <- as.matrix(dist(t(exp_mat), method = "manhattan"))
rownames(dists) <- row.names(pData(eset_norm))   # n_samples x n_samples

## ---- 3. Colours and clean-up ----------------------------------------
hmcol <- rev(colorRampPalette(brewer.pal(9, "YlOrRd"))(255))  # dark = similar
colnames(dists) <- NULL   # hide column labels (they repeat the row labels)
diag(dists) <- NA         # self-distance is 0 and would dominate the scale

# Names here must match the labels used in disease_names exactly
ann_colors <- list(
  disease = c(normal = "green", `gastric carcinoma` = "red")
)

## ---- 4. Draw the heatmap --------------------------------------------
pheatmap(dists,
         col               = hmcol,
         annotation_row    = annotation_for_heatmap,
         annotation_colors = ann_colors,
         legend            = TRUE,
         treeheight_row    = 0,
         legend_breaks     = c(min(dists, na.rm = TRUE),
                               max(dists, na.rm = TRUE)),
         legend_labels     = c("small distance", "large distance"),
         main              = "Clustering heatmap")

## ---- Optional: save to file -----------------------------------------
# pheatmap(dists, col = hmcol, annotation_row = annotation_for_heatmap,
#          annotation_colors = ann_colors, treeheight_row = 0,
#          legend_breaks = c(min(dists, na.rm = TRUE), max(dists, na.rm = TRUE)),
#          legend_labels = c("small distance", "large distance"),
#          main = "Clustering heatmap",
#          filename = "sample_heatmap.png", width = 9, height = 8)