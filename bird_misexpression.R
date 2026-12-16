library(DESeq2)

base_dir <- "~/regulatory_theory/counts_downsampled_bams/chicken-quail/new_analysis_0824_noDedup/organized_data/summed_counts"
outdir   <- "~/regulatory_theory/deseq2_outputs_0814_new_analysis/chicken-quail"

def1_dir <- file.path(outdir, "def1")
def2_dir <- file.path(outdir, "def2")
dir.create(def1_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(def2_dir, recursive = TRUE, showWarnings = FALSE)

# summed counts, stages X and XIV kept separate
# parent tables: Geneid, Chr, samples
# hybrid tables: gene_id, Chr_chicken, Chr_quail, samples (the two alleles already summed)
chicken_X   <- read.csv(file.path(base_dir, "chicken_X.csv"),   check.names = FALSE)
chicken_XIV <- read.csv(file.path(base_dir, "chicken_XIV.csv"), check.names = FALSE)
quail_X     <- read.csv(file.path(base_dir, "quail_X.csv"),     check.names = FALSE)
quail_XIV   <- read.csv(file.path(base_dir, "quail_XIV.csv"),   check.names = FALSE)
hybrid_X    <- read.csv(file.path(base_dir, "hybrid_X.csv"),    check.names = FALSE)
hybrid_XIV  <- read.csv(file.path(base_dir, "hybrid_XIV.csv"),  check.names = FALSE)

# def1: hybrid vs each parent, all genes
# def2: only genes conserved between the parents + def1
# (chicken vs quail not significant, and significantly within 2-fold)

fit_pair <- function(counts_a, counts_b, label_a, label_b, gene_ids) {
  mat <- as.matrix(cbind(counts_a, counts_b))
  storage.mode(mat) <- "numeric"
  rownames(mat) <- gene_ids
  colnames(mat) <- c(paste0(label_a, "_", seq_len(ncol(counts_a))),
                     paste0(label_b, "_", seq_len(ncol(counts_b))))

  genotype <- factor(rep(c(label_a, label_b), c(ncol(counts_a), ncol(counts_b))),
                     levels = c(label_a, label_b))
  coldata  <- data.frame(genotype = genotype, row.names = colnames(mat))

  dds <- DESeqDataSetFromMatrix(mat, coldata, design = ~ genotype)
  DESeq(dds)
}

get_sample_columns <- function(df) {
  colnames(df)[grepl("_(male|female)$", colnames(df))]
}

run_stage_sex <- function(chicken_df, quail_df, hybrid_df,
                          stage, sex, alpha = 0.05, lfc_threshold = 1) {

  cat("\n============================================================\n")
  cat("STAGE:", stage, "| SEX:", sex, "\n")
  cat("============================================================\n")

  gene2chr_chicken <- setNames(as.character(hybrid_df$Chr_chicken),
                               as.character(hybrid_df$gene_id))
  gene2chr_quail   <- setNames(as.character(hybrid_df$Chr_quail),
                               as.character(hybrid_df$gene_id))

  add_chr <- function(res) {
    d   <- as.data.frame(res)
    ids <- rownames(d)
    cbind(Geneid      = ids,
          Chr_chicken = unname(gene2chr_chicken[ids]),
          Chr_quail   = unname(gene2chr_quail[ids]),
          d)
  }

  chicken_cols <- get_sample_columns(chicken_df)
  quail_cols   <- get_sample_columns(quail_df)
  hyb_cols     <- get_sample_columns(hybrid_df)

  chicken_samples <- chicken_cols[grepl(paste0("_chicken_", sex, "$"), chicken_cols, ignore.case = TRUE)]
  quail_samples   <- quail_cols[grepl(paste0("_quail_", sex, "$"),     quail_cols,   ignore.case = TRUE)]
  hyb_samples     <- hyb_cols[grepl(paste0("_", sex, "$"),             hyb_cols,     ignore.case = TRUE)]

  cat("\nChicken samples:\n"); print(chicken_samples)
  cat("Quail samples:\n");     print(quail_samples)
  cat("Hybrid samples:\n");    print(hyb_samples)

  if (length(chicken_samples) == 0) stop("No Chicken samples for stage ", stage, ", sex ", sex)
  if (length(quail_samples)   == 0) stop("No Quail samples for stage ",   stage, ", sex ", sex)
  if (length(hyb_samples)     == 0) stop("No Hybrid samples for stage ",  stage, ", sex ", sex)

  # hybrid gene_id is chickenID__quailID
  hybrid_ids  <- as.character(hybrid_df$gene_id)
  chicken_ids <- sub("__.*$", "", hybrid_ids)
  quail_ids   <- sub("^.*__", "", hybrid_ids)

  m_chicken <- match(chicken_ids, chicken_df$Geneid)
  m_quail   <- match(quail_ids,   quail_df$Geneid)

  # keep genes found in both parent tables
  keep <- !is.na(m_chicken) & !is.na(m_quail)
  ids  <- hybrid_ids[keep]

  cat("\nHybrid genes:", length(hybrid_ids),
      "| common with both parents:", sum(keep), "\n")
  if (sum(keep) == 0) stop("No common genes found. Check Geneid / gene_id formats.")

  p_chicken <- chicken_df[m_chicken[keep], chicken_samples, drop = FALSE]
  p_quail   <- quail_df[  m_quail[keep],   quail_samples,   drop = FALSE]
  h         <- hybrid_df[ keep,            hyb_samples,     drop = FALSE]

  # hybrid vs each parent
  dds_chicken    <- fit_pair(p_chicken, h, "Chicken", "hyb", ids)
  res_vs_chicken <- results(dds_chicken, contrast = c("genotype", "hyb", "Chicken"))

  dds_quail    <- fit_pair(p_quail, h, "Quail", "hyb", ids)
  res_vs_quail <- results(dds_quail, contrast = c("genotype", "hyb", "Quail"))

  # chicken vs quail, pick the conserved genes for def2
  dds_par <- fit_pair(p_chicken, p_quail, "Chicken", "Quail", ids)
  p_diff  <- results(dds_par, contrast = c("genotype", "Quail", "Chicken"))
  p_equiv <- results(dds_par, contrast = c("genotype", "Quail", "Chicken"),
                     lfcThreshold = lfc_threshold, altHypothesis = "lessAbs")  # within 2-fold

  conserved <- !is.na(p_diff$padj)  & p_diff$padj  >= alpha &
    !is.na(p_equiv$padj) & p_equiv$padj <  alpha
  conserved_ids <- ids[conserved]
  cat("Parent-conserved genes:", length(conserved_ids), "\n")

  def1_out <- file.path(def1_dir, paste0("stage_", stage), sex)
  def2_out <- file.path(def2_dir, paste0("stage_", stage), sex)
  dir.create(def1_out, recursive = TRUE, showWarnings = FALSE)
  dir.create(def2_out, recursive = TRUE, showWarnings = FALSE)

  df_chicken <- add_chr(res_vs_chicken)
  df_quail   <- add_chr(res_vs_quail)

  # def1, all genes
  write.csv(df_chicken, file.path(def1_out, "hybrid_vs_chicken.csv"), row.names = FALSE)
  write.csv(df_quail,   file.path(def1_out, "hybrid_vs_quail.csv"),   row.names = FALSE)

  # def2, conserved genes only
  write.csv(subset(df_chicken, Geneid %in% conserved_ids),
            file.path(def2_out, "hybrid_vs_chicken.csv"), row.names = FALSE)
  write.csv(subset(df_quail,   Geneid %in% conserved_ids),
            file.path(def2_out, "hybrid_vs_quail.csv"),   row.names = FALSE)

  write.csv(add_chr(p_diff), file.path(def2_out, "chicken_vs_quail.csv"), row.names = FALSE)

  cat("def1:", def1_out, "\n")
  cat("def2:", def2_out, "\n")

  invisible(list(res_vs_chicken = res_vs_chicken,
                 res_vs_quail   = res_vs_quail,
                 parent_diff    = p_diff,
                 parent_equiv   = p_equiv,
                 conserved_ids  = conserved_ids))
}

stages <- list(
  X   = list(chicken = chicken_X,   quail = quail_X,   hybrid = hybrid_X),
  XIV = list(chicken = chicken_XIV, quail = quail_XIV, hybrid = hybrid_XIV)
)

for (stage in names(stages)) {
  for (sex in c("male", "female")) {
    run_stage_sex(stages[[stage]]$chicken,
                  stages[[stage]]$quail,
                  stages[[stage]]$hybrid,
                  stage = stage, sex = sex)
  }
}
