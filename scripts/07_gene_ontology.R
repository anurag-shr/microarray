# GO enrichment analysis with clusterProfiler
# Input: limma top table CSV with gene symbols in the column "SYMBOL"

# Run once, then keep commented out
# BiocManager::install(c("clusterProfiler", "enrichplot", "org.Hs.eg.db"))

library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
library(dplyr)      # needed for %>% and filter(); without it, filter() is stats::filter

# ---- 1. Load the DGE table ---------------------------------------------------
# No row.names = 1: the genes are in the SYMBOL column, and probe/row IDs in the
# first column are not gene symbols.
dge_df <- read.csv("finalize_table.csv", stringsAsFactors = FALSE)

colnames(dge_df)    # expect SYMBOL, logFC, AveExpr, t, P.Value, adj.P.Val, B
head(dge_df$SYMBOL)

# ---- Helper: clean a vector of symbols ------------------------------------------
# Affymetrix annotation can give empty symbols, NAs, multi-gene entries like
# "GENE1 /// GENE2", and the same gene on several probes.
clean_symbols <- function(x) {
  x <- as.character(x)
  x <- trimws(sub(" ///.*$", "", x))   # keep the first symbol of "A /// B"
  x <- x[!is.na(x) & x != ""]
  unique(x)
}

# ---- 2. Background universe: every gene that was tested -------------------------
background_genes <- clean_symbols(dge_df$SYMBOL)

# ---- 3. Significant DE genes --------------------------------------------------
# Filter on logFC (fold change), not AveExpr (average expression level).
sig_df <- dge_df %>%
  filter(adj.P.Val < 0.05, abs(logFC) > 0.5)   # 0.5 = ~1.4-fold; 1 (2-fold) is also common

target_genes <- clean_symbols(sig_df$SYMBOL)

# ---- Sanity checks before enrichment ----------------------------------------------
cat("Significant genes:", length(target_genes),
    "| Background genes:", length(background_genes), "\n")
cat("Target symbols recognised by org.Hs.eg.db:",
    sum(target_genes %in% keys(org.Hs.eg.db, keytype = "SYMBOL")), "\n")
stopifnot(length(target_genes) > 0)

# ---- 4. GO enrichment ---------------------------------------------------------
go_results <- enrichGO(
  gene          = target_genes,
  universe      = background_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = FALSE     # IDs are already symbols; TRUE is only needed for Entrez/Ensembl
)

# ---- 5. Save and plot ---------------------------------------------------------
go_df <- as.data.frame(go_results)
cat("Enriched GO terms:", nrow(go_df), "\n")
write.csv(go_df, "GO_Enrichment_Results.csv", row.names = FALSE)

if (nrow(go_df) > 0) {
  dotplot(go_results, showCategory = 15) +
    ggplot2::ggtitle("GO Biological Process Enrichment")
} else {
  message("No enriched terms at these cutoffs - try loosening pvalueCutoff/qvalueCutoff ",
          "or check the gene lists above.")
}
