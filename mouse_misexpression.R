library(DESeq2)

hyb_raw_counts   <- read.csv('~/regulatory_theory/counts_downsampled_bams/mouse/new_analysis_0811_noDedup/cleaned_featureCounts_output/HYB_fc_cleaned.counts.txt', sep = '\t')
dom_raw_counts   <- read.csv('~/regulatory_theory/counts_downsampled_bams/mouse/new_analysis_0811_noDedup/cleaned_featureCounts_output/DOM_parent_fc_cleaned.counts.txt', sep = '\t')
spret_raw_counts <- read.csv('~/regulatory_theory/counts_downsampled_bams/mouse/new_analysis_0811_noDedup/cleaned_featureCounts_output/SPRET_parent_fc_cleaned.counts.txt', sep = '\t')

mouse_prot_coding_genes <- read.table(
  '~/regulatory_theory/analyses_08142026_corrected/mouse/GRCm39.prot_coding.txt',
  header = FALSE, stringsAsFactors = FALSE)
prot_coding_ids <- mouse_prot_coding_genes[[1]]

# protein-coding genes only
subset_mouse_counts <- function(df, prot_coding_ids) {
  df[!grepl("(^|;)MT(;|$)", df$Chr) & df$Geneid %in% prot_coding_ids, ]
}

hyb_counts   <- subset_mouse_counts(hyb_raw_counts,   prot_coding_ids)
dom_counts   <- subset_mouse_counts(dom_raw_counts,   prot_coding_ids)
spret_counts <- subset_mouse_counts(spret_raw_counts, prot_coding_ids)

hyb_female   <- c("SRR8568545_female", "SRR8568546_female", "SRR8568549_female", "SRR8568551_female")
hyb_male     <- c("SRR8568544_male",   "SRR8568547_male",   "SRR8568550_male",   "SRR8568552_male")
dom_female   <- c("SRR8568534_female", "SRR8568536_female", "SRR8568538_female", "SRR8568541_female", "SRR8568543_female")
dom_male     <- c("SRR8568535_male",   "SRR8568537_male",   "SRR8568539_male",   "SRR8568540_male",   "SRR8568542_male")
spret_female <- c("SRR8568554_female", "SRR8568556_female", "SRR8568558_female", "SRR8568560_female", "SRR8568562_female")
spret_male   <- c("SRR8568553_male",   "SRR8568555_male",   "SRR8568557_male",   "SRR8568559_male",   "SRR8568561_male")

gene2chr <- setNames(sub(";.*", "", hyb_counts$Chr), hyb_counts$Geneid)

# def1: hybrid higher than both parents, or lower than both
# def2: only for genes conserved between the parents + def1
# (Dom vs Spret not significant, and significantly within 2-fold)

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

run_misexpr_one_sex <- function(dom_samples, spret_samples, hyb_samples,
                                alpha = 0.05) {

  common <- Reduce(intersect, list(dom_counts$Geneid, spret_counts$Geneid, hyb_counts$Geneid))

  p_dom <- dom_counts[  match(common, dom_counts$Geneid),   dom_samples]
  p_spr <- spret_counts[match(common, spret_counts$Geneid), spret_samples]
  h     <- hyb_counts[  match(common, hyb_counts$Geneid),   hyb_samples]

  # hybrid vs each parent
  dds_dom <- fit_pair(p_dom, h, "Dom", "hyb", common)
  vd <- results(dds_dom, contrast = c("genotype", "hyb", "Dom"))

  dds_spr <- fit_pair(p_spr, h, "Spret", "hyb", common)
  vs <- results(dds_spr, contrast = c("genotype", "hyb", "Spret"))

  dds_par <- fit_pair(p_dom, p_spr, "Dom", "Spret", common)
  p_diff  <- results(dds_par, contrast = c("genotype", "Spret", "Dom"))
  p_equiv <- results(dds_par, contrast = c("genotype", "Spret", "Dom"),
                     lfcThreshold = 1, altHypothesis = "lessAbs")  # within 2-fold

  # def1
  ok1  <- !is.na(vd$padj) & !is.na(vs$padj)
  up   <- ok1 & vd$padj < alpha & vs$padj < alpha & vd$log2FoldChange > 0 & vs$log2FoldChange > 0
  down <- ok1 & vd$padj < alpha & vs$padj < alpha & vd$log2FoldChange < 0 & vs$log2FoldChange < 0

  # conserved between parents
  conserved <- !is.na(p_diff$padj)  & p_diff$padj  >= alpha &
    !is.na(p_equiv$padj) & p_equiv$padj <  alpha

  out <- data.frame(
    gene              = common,
    Chr               = gene2chr[common],
    baseMean          = vd$baseMean,  # Dom + hyb samples only
    lfc_vs_dom        = vd$log2FoldChange, padj_vs_dom   = vd$padj,
    lfc_vs_spret      = vs$log2FoldChange, padj_vs_spret = vs$padj,
    lfc_parent        = p_diff$log2FoldChange,  # Spret vs Dom
    padj_parent_diff  = p_diff$padj,
    padj_parent_equiv = p_equiv$padj,
    parent_conserved  = conserved,
    misexpr_up        = up,
    misexpr_down      = down,
    misexpr_def2_up   = conserved & up,
    misexpr_def2_down = conserved & down,
    row.names         = NULL)

  list(dds_dom = dds_dom, dds_spret = dds_spr, dds_parent = dds_par,
       res_vs_dom = vd, res_vs_spret = vs,
       res_parent_diff = p_diff, res_parent_equiv = p_equiv, misexpr = out)
}

add_chr <- function(res) {
  d <- as.data.frame(res)
  cbind(Geneid = rownames(d), Chr = gene2chr[rownames(d)], d)
}

male   <- run_misexpr_one_sex(dom_male,   spret_male,   hyb_male)
female <- run_misexpr_one_sex(dom_female, spret_female, hyb_female)

outdir      <- "/Users/jiachenli/regulatory_theory/deseq2_outputs_0814_new_analysis/mouse/pairwise/misexpr_def1/"
outdir_def2 <- "/Users/jiachenli/regulatory_theory/deseq2_outputs_0814_new_analysis/mouse/pairwise/misexpr_def2/"
dir.create(outdir,      recursive = TRUE, showWarnings = FALSE)
dir.create(outdir_def2, recursive = TRUE, showWarnings = FALSE)

# conserved genes in each sex
cons_male   <- male$misexpr$gene[male$misexpr$parent_conserved]
cons_female <- female$misexpr$gene[female$misexpr$parent_conserved]

# def1, all genes
write.csv(add_chr(male$res_vs_dom),     file.path(outdir, "res_male_hybrid_vs_Dom.csv"),     row.names = FALSE)
write.csv(add_chr(male$res_vs_spret),   file.path(outdir, "res_male_hybrid_vs_Spret.csv"),   row.names = FALSE)
write.csv(add_chr(female$res_vs_dom),   file.path(outdir, "res_female_hybrid_vs_Dom.csv"),   row.names = FALSE)
write.csv(add_chr(female$res_vs_spret), file.path(outdir, "res_female_hybrid_vs_Spret.csv"), row.names = FALSE)

# def2, conserved genes only
write.csv(subset(add_chr(male$res_vs_dom),     Geneid %in% cons_male),   file.path(outdir_def2, "res_male_hybrid_vs_Dom.csv"),     row.names = FALSE)
write.csv(subset(add_chr(male$res_vs_spret),   Geneid %in% cons_male),   file.path(outdir_def2, "res_male_hybrid_vs_Spret.csv"),   row.names = FALSE)
write.csv(subset(add_chr(female$res_vs_dom),   Geneid %in% cons_female), file.path(outdir_def2, "res_female_hybrid_vs_Dom.csv"),   row.names = FALSE)
write.csv(subset(add_chr(female$res_vs_spret), Geneid %in% cons_female), file.path(outdir_def2, "res_female_hybrid_vs_Spret.csv"), row.names = FALSE)
