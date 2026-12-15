## =====================================================================
## Microarray Data Analysis | How to annotate your Probe IDs
## Science For Everyone (YouTube, 14 Apr 2024) — code as shown on screen
## Dataset: E-GEOD-19826 (Affymetrix HG-U133 Plus 2.0)
## =====================================================================


library(hgu133plus2.db)

### Annotation with "hgu133plus2.db" ###

anno_palmieri1 <- AnnotationDbi::select(hgu133plus2.db,
                                        keys = (featureNames(palmieri_eset_norm)),
                                        columns = c("SYMBOL", "GENENAME"),
                                        keytype = "PROBEID")
anno_palmieri1 <- subset(anno_palmieri1, !is.na(SYMBOL))


#Removing multiple mappings##

anno_grouped <- group_by(anno_palmieri1, PROBEID)
anno_summarized <-
  dplyr::summarize(anno_grouped, no_of_matches = n_distinct(SYMBOL))

anno_filtered <- filter(anno_summarized, no_of_matches > 1)


probe_stats <- anno_filtered

nrow(probe_stats)
ids_to_exlude <- (featureNames(palmieri_eset_norm) %in% probe_stats$PROBEID)

table(ids_to_exlude)

palmieri_final <- subset(palmieri_eset_norm, !ids_to_exlude)

validObject(palmieri_final)
head(palmieri_final)

fData(palmieri_final)$PROBEID <- rownames(fData(palmieri_final))

fData(palmieri_final) <- left_join(fData(palmieri_final), anno_palmieri1)


### restore rownames after left_join ###

rownames(fData(palmieri_final)) <- fData(palmieri_final)$PROBEID
validObject(palmieri_final)

Biobase::pData(palmieri_final)

write.csv(palmieri_final, "palmieri_final11.csv")
