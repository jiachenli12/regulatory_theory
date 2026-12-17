library(DESeq2)

base_dir <- "~/regulatory_theory/counts_downsampled_bams/chicken-quail/new_analysis_0824_noDedup/organized_data/summed_counts"
outdir   <- "~/regulatory_theory/deseq2_outputs_0814_new_analysis/chicken-quail/parent_species_and_sex_DE"

test_pair <- function(counts_a, counts_b, label_a, label_b, gene_ids) {
  mat <- as.matrix(cbind(counts_a, counts_b))
  storage.mode(mat) <- "numeric"
  rownames(mat) <- gene_ids
  coldata <- data.frame(group = factor(rep(c(label_a, label_b), c(ncol(counts_a), ncol(counts_b))),
                                       levels = c(label_a, label_b)),
                        row.names = colnames(mat))
  dds <- DESeq(DESeqDataSetFromMatrix(mat, coldata, design = ~ group))
  as.data.frame(results(dds, contrast = c("group", label_b, label_a)))
}

sex_cols <- function(df, species, sex) {
  cols <- grep(paste0("_", species, "_", sex, "$"), colnames(df), value = TRUE)
  if (length(cols) == 0) stop("No ", species, " ", sex, " samples found")
  cols
}

for (stage in c("X", "XIV")) {

  chicken <- read.csv(file.path(base_dir, paste0("chicken_", stage, ".csv")), check.names = FALSE)
  quail   <- read.csv(file.path(base_dir, paste0("quail_",   stage, ".csv")), check.names = FALSE)

  # gene_id in the hybrid table is chickenID__quailID
  orth <- as.character(read.csv(file.path(base_dir, paste0("hybrid_", stage, ".csv")),
                                check.names = FALSE)$gene_id)
  ch_row <- match(sub("__.*$", "", orth), chicken$Geneid)
  qu_row <- match(sub("^.*__", "", orth), quail$Geneid)
  keep   <- !is.na(ch_row) & !is.na(qu_row)
  ch_row <- ch_row[keep]; qu_row <- qu_row[keep]; ids <- orth[keep]

  stage_out <- file.path(outdir, paste0("stage_", stage))
  dir.create(stage_out, recursive = TRUE, showWarnings = FALSE)

  # quail vs chicken in each sex, orthologs only
  for (sex in c("male", "female")) {
    res <- test_pair(chicken[ch_row, sex_cols(chicken, "chicken", sex), drop = FALSE],
                     quail[qu_row,   sex_cols(quail,   "quail",   sex), drop = FALSE],
                     "Chicken", "Quail", ids)
    write.csv(cbind(Geneid = ids, Chr_chicken = chicken$Chr[ch_row], Chr_quail = quail$Chr[qu_row], res),
              file.path(stage_out, paste0("res_", sex, "_Quail_vs_Chicken.csv")), row.names = FALSE)
  }

  # male vs female in each species, all genes
  res <- test_pair(chicken[, sex_cols(chicken, "chicken", "female"), drop = FALSE],
                   chicken[, sex_cols(chicken, "chicken", "male"),   drop = FALSE],
                   "female", "male", chicken$Geneid)
  write.csv(cbind(Geneid = chicken$Geneid, Chr = chicken$Chr, res),
            file.path(stage_out, "res_Chicken_male_vs_female.csv"), row.names = FALSE)

  res <- test_pair(quail[, sex_cols(quail, "quail", "female"), drop = FALSE],
                   quail[, sex_cols(quail, "quail", "male"),   drop = FALSE],
                   "female", "male", quail$Geneid)
  write.csv(cbind(Geneid = quail$Geneid, Chr = quail$Chr, res),
            file.path(stage_out, "res_Quail_male_vs_female.csv"), row.names = FALSE)
}
