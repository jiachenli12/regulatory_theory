library(DESeq2)

hyb_raw_counts <- read.csv('~/regulatory_theory/counts_downsampled_bams/worm/0821_correct_downsample_noDedup/compmap_output/all_hybrid_counts.tsv', sep = '\t')
cbr_raw_counts <- read.csv('~/regulatory_theory/counts_downsampled_bams/worm/0821_correct_downsample_noDedup/cleaned_featureCounts_output/thomas_briggsae_parent_downsampled.counts.txt', sep = '\t')
cni_raw_counts <- read.csv('~/regulatory_theory/counts_downsampled_bams/worm/0821_correct_downsample_noDedup/cleaned_featureCounts_output/nigoni_parent_downsampled_cleaned.counts.txt', sep = '\t')

hyb_male    <- c("SRR12532518", "SRR12532519", "SRR12532520")
hyb_female  <- c("SRR12532505", "SRR12532521", "SRR12532522")

#cbr_male    <- c("SRR12532515_male", "SRR12532514_male", "SRR12532516_male")
#cbr_female  <- c("SRR12532508_female", "SRR12532509_female", "SRR12532517_female")

# thomas et al data:
cbr_male    <- c("SRR580392_male", "SRR580393_male", "SRR580394_male")
cbr_female  <- c("SRR580389_female", "SRR580390_female", "SRR580391_female")

cni_male    <- c("SRR12532510_male", "SRR12532507_male", "SRR12532506_male")
cni_female  <- c("SRR12532513_female", "SRR12532512_female", "SRR12532511_female")

# hybrid gene_id is cbrID__cniID, get chr from each parent table
cbr_gene_all <- sub("__.*", "", hyb_raw_counts$gene_id)
cni_gene_all <- sub(".*__", "", hyb_raw_counts$gene_id)

gene2chr_cbr <- setNames(sub(";.*", "", cbr_raw_counts$Chr[match(cbr_gene_all, cbr_raw_counts$Geneid)]),
                         hyb_raw_counts$gene_id)
gene2chr_cni <- setNames(sub(";.*", "", cni_raw_counts$Chr[match(cni_gene_all, cni_raw_counts$Geneid)]),
                         hyb_raw_counts$gene_id)

# def1: hybrid vs each parent, all genes
# def2: only genes conserved between the parents
# (Cbr vs Cni not significant, and significantly within 2-fold)
#
fit_pair <- function(counts_a, counts_b, label_a, label_b, gene_ids) {
  mat <- as.matrix(cbind(counts_a, counts_b))
  rownames(mat) <- gene_ids
  colnames(mat) <- c(paste0(label_a, "_", seq_len(ncol(counts_a))),
                     paste0(label_b, "_", seq_len(ncol(counts_b))))

  genotype <- factor(rep(c(label_a, label_b), c(ncol(counts_a), ncol(counts_b))),
                     levels = c(label_a, label_b))
  coldata  <- data.frame(genotype = genotype, row.names = colnames(mat))

  dds <- DESeqDataSetFromMatrix(mat, coldata, design = ~ genotype)
  DESeq(dds)
}

run_misexpr_one_sex <- function(cbr_samples, cni_samples, hyb_samples,
                                alpha = 0.05) {

  # hybrid total = Cbr allele + Cni allele
  hyb_total <- hyb_raw_counts[, paste0(hyb_samples, "_Cbr")] +
    hyb_raw_counts[, paste0(hyb_samples, "_Cni")]
  colnames(hyb_total) <- hyb_samples

  cbr_gene <- sub("__.*", "", hyb_raw_counts$gene_id)
  cni_gene <- sub(".*__", "", hyb_raw_counts$gene_id)

  # keep genes found in both parent tables
  keep <- cbr_gene %in% cbr_raw_counts$Geneid & cni_gene %in% cni_raw_counts$Geneid
  ids  <- hyb_raw_counts$gene_id[keep]

  p_cbr <- cbr_raw_counts[match(cbr_gene[keep], cbr_raw_counts$Geneid), cbr_samples]
  p_cni <- cni_raw_counts[match(cni_gene[keep], cni_raw_counts$Geneid), cni_samples]
  h     <- hyb_total[keep, ]

  # hybrid vs each parent, positive LFC = higher in hybrid
  dds_cbr <- fit_pair(p_cbr, h, "Cbr", "hyb", ids)
  vc <- results(dds_cbr, contrast = c("genotype", "hyb", "Cbr"))

  dds_cni <- fit_pair(p_cni, h, "Cni", "hyb", ids)
  vn <- results(dds_cni, contrast = c("genotype", "hyb", "Cni"))

  # Cni vs Cbr, to pick the conserved genes for def2
  dds_par <- fit_pair(p_cbr, p_cni, "Cbr", "Cni", ids)
  p_diff  <- results(dds_par, contrast = c("genotype", "Cni", "Cbr"))
  p_equiv <- results(dds_par, contrast = c("genotype", "Cni", "Cbr"),
                     lfcThreshold = 1, altHypothesis = "lessAbs")  # within 2-fold

  conserved <- !is.na(p_diff$padj)  & p_diff$padj  >= alpha &
    !is.na(p_equiv$padj) & p_equiv$padj <  alpha

  list(dds_cbr = dds_cbr, dds_cni = dds_cni, dds_parent = dds_par,
       res_vs_cbr = vc, res_vs_cni = vn,
       res_parent_diff = p_diff, res_parent_equiv = p_equiv,
       conserved_ids = ids[conserved])
}

add_chr <- function(res) {
  d   <- as.data.frame(res)
  ids <- rownames(d)
  cbind(Geneid = ids, Chr_cbr = gene2chr_cbr[ids], Chr_cni = gene2chr_cni[ids], d)
}

male   <- run_misexpr_one_sex(cbr_male,   cni_male,   hyb_male)
female <- run_misexpr_one_sex(cbr_female, cni_female, hyb_female)

outdir      <- "/Users/jiachenli/regulatory_theory/deseq2_outputs_0814_new_analysis/worm/use_union_distinct_reads_of_2bams/pairwise/misexpr_def1/"
outdir_def2 <- "/Users/jiachenli/regulatory_theory/deseq2_outputs_0814_new_analysis/worm/use_union_distinct_reads_of_2bams/pairwise/misexpr_def2/"
dir.create(outdir,      recursive = TRUE, showWarnings = FALSE)
dir.create(outdir_def2, recursive = TRUE, showWarnings = FALSE)

# conserved genes in each sex
cons_male   <- male$conserved_ids
cons_female <- female$conserved_ids

# def1, all genes
write.csv(add_chr(male$res_vs_cbr),   file.path(outdir, "res_male_hybrid_vs_Cbr_thomas.csv"),   row.names = FALSE)
write.csv(add_chr(male$res_vs_cni),   file.path(outdir, "res_male_hybrid_vs_Cni.csv"),   row.names = FALSE)
write.csv(add_chr(female$res_vs_cbr), file.path(outdir, "res_female_hybrid_vs_Cbr_thomas.csv"), row.names = FALSE)
write.csv(add_chr(female$res_vs_cni), file.path(outdir, "res_female_hybrid_vs_Cni.csv"), row.names = FALSE)

# def2, conserved genes only
write.csv(subset(add_chr(male$res_vs_cbr),   Geneid %in% cons_male),   file.path(outdir_def2, "res_male_hybrid_vs_Cbr_thomas.csv"),   row.names = FALSE)
write.csv(subset(add_chr(male$res_vs_cni),   Geneid %in% cons_male),   file.path(outdir_def2, "res_male_hybrid_vs_Cni.csv"),   row.names = FALSE)
write.csv(subset(add_chr(female$res_vs_cbr), Geneid %in% cons_female), file.path(outdir_def2, "res_female_hybrid_vs_Cbr_thomas.csv"), row.names = FALSE)
write.csv(subset(add_chr(female$res_vs_cni), Geneid %in% cons_female), file.path(outdir_def2, "res_female_hybrid_vs_Cni.csv"), row.names = FALSE)

cat("MALE   conserved parents:", length(cons_male),   "\n")
cat("FEMALE conserved parents:", length(cons_female), "\n")
