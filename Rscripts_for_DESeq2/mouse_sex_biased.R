library(DESeq2)

dom   <- read.csv('~/regulatory_theory/counts_downsampled_bams/mouse/new_analysis_0811_noDedup/cleaned_featureCounts_output/DOM_parent_fc_cleaned.counts.txt', sep = '\t')
spret <- read.csv('~/regulatory_theory/counts_downsampled_bams/mouse/new_analysis_0811_noDedup/cleaned_featureCounts_output/SPRET_parent_fc_cleaned.counts.txt', sep = '\t')

prot_coding_ids <- read.table('~/regulatory_theory/analyses_08142026_corrected/mouse/GRCm39.prot_coding.txt',
                              header = FALSE, stringsAsFactors = FALSE)[[1]]

# protein-coding genes only
subset_mouse_counts <- function(df) {
  df[!grepl("(^|;)MT(;|$)", df$Chr) & df$Geneid %in% prot_coding_ids, ]
}
dom   <- subset_mouse_counts(dom)
spret <- subset_mouse_counts(spret)

dom_female   <- c("SRR8568534_female", "SRR8568536_female", "SRR8568538_female", "SRR8568541_female", "SRR8568543_female")
dom_male     <- c("SRR8568535_male",   "SRR8568537_male",   "SRR8568539_male",   "SRR8568540_male",   "SRR8568542_male")
spret_female <- c("SRR8568554_female", "SRR8568556_female", "SRR8568558_female", "SRR8568560_female", "SRR8568562_female")
spret_male   <- c("SRR8568553_male",   "SRR8568555_male",   "SRR8568557_male",   "SRR8568559_male",   "SRR8568561_male")

common  <- intersect(dom$Geneid, spret$Geneid)
dom_row <- match(common, dom$Geneid)
spr_row <- match(common, spret$Geneid)

gene2chr <- c(setNames(sub(";.*", "", dom$Chr),   dom$Geneid),
              setNames(sub(";.*", "", spret$Chr), spret$Geneid))

test_pair <- function(counts_a, counts_b, label_a, label_b, gene_ids) {
  mat <- as.matrix(cbind(counts_a, counts_b))
  rownames(mat) <- gene_ids
  coldata <- data.frame(group = factor(rep(c(label_a, label_b), c(ncol(counts_a), ncol(counts_b))),
                                       levels = c(label_a, label_b)),
                        row.names = colnames(mat))
  dds <- DESeq(DESeqDataSetFromMatrix(mat, coldata, design = ~ group))
  res <- results(dds, contrast = c("group", label_b, label_a))
  cbind(Geneid = rownames(res), Chr = unname(gene2chr[rownames(res)]), as.data.frame(res))
}

# Spret vs Dom
sp_male   <- test_pair(dom[dom_row, dom_male],   spret[spr_row, spret_male],   "Dom", "Spret", common)
sp_female <- test_pair(dom[dom_row, dom_female], spret[spr_row, spret_female], "Dom", "Spret", common)

# male vs female
sex_dom   <- test_pair(dom[, dom_female],     dom[, dom_male],     "female", "male", dom$Geneid)
sex_spret <- test_pair(spret[, spret_female], spret[, spret_male], "female", "male", spret$Geneid)

outdir <- "/Users/jiachenli/regulatory_theory/deseq2_outputs_0814_new_analysis/mouse/pairwise/parent_species_and_sex_DE/"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

write.csv(sp_male,   file.path(outdir, "res_male_Spret_vs_Dom.csv"),    row.names = FALSE)
write.csv(sp_female, file.path(outdir, "res_female_Spret_vs_Dom.csv"),  row.names = FALSE)
write.csv(sex_dom,   file.path(outdir, "res_Dom_male_vs_female.csv"),   row.names = FALSE)
write.csv(sex_spret, file.path(outdir, "res_Spret_male_vs_female.csv"), row.names = FALSE)
