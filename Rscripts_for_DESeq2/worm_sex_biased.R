library(DESeq2)

cbr <- read.csv('~/regulatory_theory/counts_downsampled_bams/worm/0821_correct_downsample_noDedup/cleaned_featureCounts_output/thomas_briggsae_parent_downsampled.counts.txt', sep = '\t')
cni <- read.csv('~/regulatory_theory/counts_downsampled_bams/worm/0821_correct_downsample_noDedup/cleaned_featureCounts_output/nigoni_parent_downsampled_cleaned.counts.txt', sep = '\t')

# gene_id in the hybrid table is cbrID__cniID, use it to match orthologs
orth <- read.csv('~/regulatory_theory/counts_downsampled_bams/worm/0821_correct_downsample_noDedup/compmap_output/all_hybrid_counts.tsv', sep = '\t')$gene_id
cbr_gene <- sub("__.*", "", orth)
cni_gene <- sub(".*__", "", orth)
keep     <- cbr_gene %in% cbr$Geneid & cni_gene %in% cni$Geneid
cbr_row  <- match(cbr_gene[keep], cbr$Geneid)
cni_row  <- match(cni_gene[keep], cni$Geneid)

cbr_male   <- c("SRR580392_male", "SRR580393_male", "SRR580394_male")
cbr_female <- c("SRR580389_female", "SRR580390_female", "SRR580391_female")
cni_male   <- c("SRR12532510_male", "SRR12532507_male", "SRR12532506_male")
cni_female <- c("SRR12532513_female", "SRR12532512_female", "SRR12532511_female")

test_pair <- function(counts_a, counts_b, label_a, label_b, gene_ids) {
  mat <- as.matrix(cbind(counts_a, counts_b))
  rownames(mat) <- gene_ids
  coldata <- data.frame(group = factor(rep(c(label_a, label_b), c(ncol(counts_a), ncol(counts_b))),
                                       levels = c(label_a, label_b)),
                        row.names = colnames(mat))
  dds <- DESeq(DESeqDataSetFromMatrix(mat, coldata, design = ~ group))
  res <- results(dds, contrast = c("group", label_b, label_a))
  cbind(Geneid = rownames(res), as.data.frame(res))
}

# Cni vs Cbr, orthologs only
sp_male   <- test_pair(cbr[cbr_row, cbr_male],   cni[cni_row, cni_male],   "Cbr", "Cni", orth[keep])
sp_female <- test_pair(cbr[cbr_row, cbr_female], cni[cni_row, cni_female], "Cbr", "Cni", orth[keep])

# male vs female, all genes in each species
sex_cbr <- test_pair(cbr[, cbr_female], cbr[, cbr_male], "female", "male", cbr$Geneid)
sex_cni <- test_pair(cni[, cni_female], cni[, cni_male], "female", "male", cni$Geneid)

outdir <- "/Users/jiachenli/regulatory_theory/deseq2_outputs_0814_new_analysis/worm/use_union_distinct_reads_of_2bams/pairwise/parent_species_and_sex_DE/"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

write.csv(sp_male,   file.path(outdir, "res_male_Cni_vs_Cbr_thomas.csv"),    row.names = FALSE)
write.csv(sp_female, file.path(outdir, "res_female_Cni_vs_Cbr_thomas.csv"),  row.names = FALSE)
write.csv(sex_cbr,   file.path(outdir, "res_Cbr_thomas_male_vs_female.csv"), row.names = FALSE)
write.csv(sex_cni,   file.path(outdir, "res_Cni_male_vs_female.csv"),        row.names = FALSE)
