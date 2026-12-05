library(dplyr)
library(readr)
library(GenomicRanges)
library(tidyr)
library(stringr)

genes <- read_tsv("data/ncbi_genes.tsv", col_select = c(1,2,5,4,7,8))
genes <- distinct(genes, Symbol, .keep_all = TRUE)
colnames(genes) = c("Symbol", "Description", "Ensembl_ID", "Chromosome", "Start", "End", "Synonyms")
genes <- drop_na(genes, Chromosome, Start, End) %>%
  filter(Chromosome %in% c(1:22, "X", "Y")) %>%
  mutate(Chromosome = paste0("chr", Chromosome),
         across(where(is.character), ~ str_replace_all(., ",", ";")))

segs <- read_tsv("data/TCGA-13-0797_tumour_cnv_segs.txt", col_select = -c(1,6,7))

genes_gr <- makeGRangesFromDataFrame(genes, keep.extra.columns = TRUE)
segs_gr <- makeGRangesFromDataFrame(segs, keep.extra.columns = TRUE)
hits <- findOverlaps(genes_gr, segs_gr)

intersections <- pintersect(genes_gr[queryHits(hits)], segs_gr[subjectHits(hits)])

# length-weighted mean CN if gene overlap multiple segments
overlap_df <- data.frame(
  Symbol = genes_gr$Symbol[queryHits(hits)],
  Copy_Number = segs_gr$Copy_Number[subjectHits(hits)],
  overlap_width = width(intersections)) %>%
  group_by(Symbol) %>%
  summarize(
    weighted_cn = round(weighted.mean(Copy_Number, w = overlap_width, na.rm = TRUE), 1),
    .groups = "drop")

annotated_genes <- left_join(genes, overlap_df, by = "Symbol") %>% dplyr::rename(Copy_Number = weighted_cn)

write.csv(annotated_genes, "cnv_vis/genes.csv", row.names = F, quote = F)
write.csv(segs, "cnv_vis/segs.csv", row.names = F, quote = F)
