# -----------------------------------------------------------------------------
#
# Script:         output_refined.R
# Author:         Taejoon Jeong (Original author)
# Last Modified:  2025-09-04
#
# Description:    This script performs an integrative multi-omics analysis of
#                 host genetics, rumen transcriptome, and microbiome data to
#                 identify biomarkers for body weight in Hanwoo Steers. The
#                 analysis includes data loading, preprocessing, differential
#                 expression analysis, sPLS-DA, and DIABLO for data integration.
#
# -----------------------------------------------------------------------------


# =============================================================================
# SECTION 1: SETUP & CONFIGURATION
# =============================================================================

# --- 1.1. Load Required Libraries ---
message("Loading required libraries...")
required_libraries <- c(
  "ANCOMBC", "qiime2R", "mixOmics", "data.table", "tibble", "dplyr", "compositions",
  "caret", "DESeq2", "openxlsx", "org.Bt.eg.db", "clusterProfiler", "biomaRt",
  "igraph", "ggplot2", "stringr", "ALDEx2", "BiocParallel", "glmnet",
  "TwoSampleMR", "emmeans", "ggpubr", "reshape2", "rstatix", "tidyr", "ggrepel", "pheatmap", "purrr", "patchwork"
)

suppressPackageStartupMessages({
  lapply(required_libraries, library, character.only = TRUE)
})

# --- 1.2. Set Analysis Parameters ---
message("Setting analysis parameters...")
TARGET_VARIABLE <- "BW"
GENE_TISSUES <- c("RUM")
MICROBIOME_SITES <- c("RUM")
RANDOM_SEED <- 123
set.seed(RANDOM_SEED)

# --- 1.3. Define File Paths ---
BASE_DIR <- getwd()

# Input file paths
phenotype_file       <- file.path(BASE_DIR, "data", "phenotype_v3.csv")
snp_file             <- file.path(BASE_DIR, "data", "SNPs", "results", "snp", "snp_matrix.raw")
gene_expression_file <- file.path(BASE_DIR, "data", "mRNA", "results", "featureCounts", "gene_counts.txt")
feature_table_file   <- file.path(BASE_DIR, "data", "16s_rRNA", "results", "dada2", "merged", "rel-genus-table.qza")
bim_file             <- file.path(BASE_DIR, "data", "SNPs", "PLINK_64마리", "hanwoo_qc.bim")

# Output directory structure
run_title      <- paste0(Sys.Date(), "_paper_analysis")
results_folder <- file.path(BASE_DIR, "results", "integrated_analysis", run_title)
plots_folder   <- file.path(results_folder, "plots")

# --- 1.4. Create Output Directories ---
create_folder <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
    message("Created directory: ", path)
  }
}
message("Creating output directories...")
create_folder(results_folder)
create_folder(plots_folder)


# =============================================================================
# SECTION 2: CUSTOM FUNCTIONS
# =============================================================================
get_gene_results <- function(gene, traits, ids, gene_strs) {
  coldata <- traits %>%
    filter(Subject_ID %in% ids) %>%
    column_to_rownames("Subject_ID")

  dds <- DESeqDataSetFromMatrix(
    countData = gene,
    colData = coldata,
    design = ~Group
  )
  dds <- DESeq(dds)
  deseq_res <- results(dds)

  deseq_res_df <- deseq_res %>%
    as.data.frame() %>%
    rownames_to_column("Geneid") %>%
    mutate(Symbol = mapIds(org.Bt.eg.db, keys = Geneid, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")) %>%
    filter(!is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1) %>%
    arrange(padj)

  deg <- deseq_res_df$Geneid
  message(paste0("Number of DEGs found: ", length(deg)))

  # Use VST normalized data for DIABLO
  diablo_input <- vst(dds, blind = FALSE) %>%
    assay() %>%
    t()
  diablo_input <- diablo_input[, deg]

  return(list(deg = deg, deseq_res = deseq_res_df, diablo = diablo_input, dds = dds))
}

get_microbiome_results <- function(feature_table, traits, ids, microbiome_strs, target) {
  meta_data <- traits %>%
    filter(Subject_ID %in% ids) %>%
    column_to_rownames("Subject_ID")

  se <- TreeSummarizedExperiment::TreeSummarizedExperiment(
    assays = SummarizedExperiment::SimpleList(counts = feature_table),
    colData = S4Vectors::DataFrame(meta_data)
  )

  ancom_res <- ancombc2(
    data = se, assay_name = "counts", tax_level = NULL,
    fix_formula = "Group", p_adj_method = "holm",
    group = "Group", struc_zero = TRUE, neg_lb = TRUE,
    alpha = 0.05, n_cl = 2, verbose = TRUE
  )

  ancom_df <- data.frame(
    Feature = ancom_res$res$taxon,
    Beta = ancom_res$res$lfc_GroupHigh,
    SE = ancom_res$res$se_GroupHigh,
    W = ancom_res$res$W_GroupHigh,
    p.val = ancom_res$res$p_GroupHigh,
    q.val = ancom_res$res$q_GroupHigh,
    DA = ancom_res$res$diff_GroupHigh
  ) %>%
    filter(DA == TRUE)

  dam <- ancom_df$Feature
  message(paste0("Number of DAMs found: ", length(dam)))
  
  # Use CLR transformed data for DIABLO
  clr_transformed <- compositions::clr(t(feature_table) + 1) # Add pseudo-count for CLR
  diablo_input <- clr_transformed[, dam]
  
  return(list(ancom_res = ancom_df, diablo = diablo_input))
}

get_spls_results <- function(X, Y, ncomp = 5, nrepeat = 10, folds = 5, dist = "max.dist", progressBar = FALSE) {
  perf.spls <- perf(
    spls(X, Y, ncomp = ncomp),
    validation = "Mfold",
    folds = folds,
    nrepeat = nrepeat,
    progressBar = progressBar,
    dist = dist
  )

  list.keepX <- c(seq(10, 50, 10), seq(100, 300, 50))
  
  tune.spls <- tune.spls(X, Y,
    ncomp = perf.spls$choice.ncomp,
    test.keepX = list.keepX,
    validation = "Mfold",
    folds = folds,
    nrepeat = nrepeat,
    dist = dist,
    progressBar = FALSE
  )

  optimal.keepX <- tune.spls$choice.keepX
  optimal.ncomp <- length(optimal.keepX)

  final_model <- spls(X, Y,
    ncomp = optimal.ncomp,
    keepX = optimal.keepX
  )
  return(final_model)
}

plot_snp_gene_box <- function(gene_name, snp_name, p_val) {
  gene_symbol <- mapIds(org.Bt.eg.db, keys = gene_name, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
  
  df <- data.frame(
    gene = as.numeric(vst_df[gene_name, ]),
    snp = as.factor(snp_df[snp_name, ])
  )
  
  p <- ggplot(df, aes(x = snp, y = gene)) +
    geom_boxplot(aes(fill = snp), outlier.shape = NA) +
    geom_jitter(width = 0.1, alpha = 0.5) +
    labs(
      title = paste0(gene_symbol, " ~ ", snp_name),
      subtitle = paste0("p.adj = ", format(p_val, scientific = TRUE, digits = 3)),
      x = snp_name, y = "Normalized gene expression"
    ) +
    theme_bw() +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold.italic")
    )
  return(p)
}

plot_gene_micro_scatter <- function(microbe_name, gene_name, p_val) {
  gene_symbol <- mapIds(org.Bt.eg.db, keys = gene_name, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
  
  df <- data.frame(
    gene = as.numeric(vst_df[gene_name, ]),
    microbe = as.numeric(clr_df[microbe_name, ])
  )
  
  p <- ggplot(df, aes(x = microbe, y = gene)) +
    geom_point() +
    geom_smooth(method = "lm", se = FALSE) +
    labs(
      title = paste0(gene_symbol, " ~ ", str_split(microbe_name, "\\.")[[1]][7]),
      subtitle = paste0("p.adj = ", format(p_val, scientific = TRUE, digits = 3)),
      x = "CLR-transformed abundance", y = "Normalized gene expression"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(face = "bold.italic")
    )
  return(p)
}


# =============================================================================
# SECTION 3: DATA LOADING AND PREPROCESSING
# =============================================================================

# --- 3.1. Phenotype Data ---
message("Loading and preprocessing phenotype data...")
phenotype <- read.csv(phenotype_file, row.names = 1, stringsAsFactors = FALSE) %>%
  rownames_to_column("Subject_ID") %>%
  mutate(Group = ifelse(!!sym(TARGET_VARIABLE) > median(!!sym(TARGET_VARIABLE)), "High", "Low")) %>%
  mutate(Group = factor(Group, levels = c("Low", "High")))

subject_entity_IDs <- phenotype$Subject_ID

# --- 3.2. SNP Data ---
message("Loading and preprocessing SNP data...")
snp_data <- fread(snp_file, data.table = FALSE) %>%
  select(-c(IID, PAT, MAT, SEX, PHENOTYPE)) %>%
  rename(Subject_ID = FID) %>%
  filter(Subject_ID %in% subject_entity_IDs) %>%
  column_to_rownames("Subject_ID")

bim <- fread(bim_file, data.table = FALSE, header = FALSE, col.names = c("chr", "snp", "cm", "pos", "a1", "a2"))

# --- 3.3. Gene Expression (mRNA) Data ---
message("Loading and preprocessing gene expression data...")
gene_expression <- fread(gene_expression_file, data.table = FALSE) %>%
  column_to_rownames("Geneid") %>%
  select(contains(GENE_TISSUES))
colnames(gene_expression) <- gsub("_.*", "", colnames(gene_expression))
gene_expression <- gene_expression[, subject_entity_IDs]

# --- 3.4. Microbiome (16S rRNA) Data ---
message("Loading and preprocessing microbiome data...")
feature_table <- read_qza(feature_table_file)$data
feature_table <- feature_table[, subject_entity_IDs]

message("All data loaded and preprocessed.")


# =============================================================================
# SECTION 4: INTEGRATIVE ANALYSIS
# =============================================================================

# --- 4.1. Omics-specific Analysis ---
message("Performing omics-specific analyses (DESeq2, ANCOMBC)...")
gene_res <- get_gene_results(gene_expression, phenotype, subject_entity_IDs, GENE_TISSUES)
microbiome_res <- get_microbiome_results(feature_table, phenotype, subject_entity_IDs, MICROBIOME_SITES, TARGET_VARIABLE)
dds <- gene_res$dds # extract DESeqDataSet object

# --- 4.2. sPLS-DA on SNP Data ---
message("Running sPLS-DA on SNP data...")
Y <- phenotype$Group
X_snp <- snp_data[phenotype$Subject_ID, ]
spls_snp <- get_spls_results(X_snp, Y)
selected_snps <- selectVar(spls_snp, comp = 1)$name

diablo_snp <- X_snp[, selected_snps]

# --- 4.3. DIABLO for Multi-Omics Integration ---
message("Integrating multi-omics data with DIABLO...")
data <- list(SNP = diablo_snp,
             Gene = gene_res$diablo,
             Microbiome = microbiome_res$diablo)
Y_diablo <- phenotype$Group
design <- matrix(0.1, ncol = length(data), nrow = length(data),
                 dimnames = list(names(data), names(data)))
diag(design) <- 0

diablo_model <- block.splsda(X = data, Y = Y_diablo, ncomp = 5, design = design)
perf_diablo <- perf(diablo_model, validation = 'Mfold', folds = 5, nrepeat = 10)
ncomp <- perf_diablo$choice.ncomp$WeightedVote["max.dist"]
test.keepX <- list(SNP = c(5, 15), Gene = c(5, 15), Microbiome = c(5, 15))

tune_diablo <- tune.block.splsda(X = data, Y = Y_diablo, ncomp = ncomp,
                                 test.keepX = test.keepX, validation = 'Mfold',
                                 folds = 5, nrepeat = 1, dist = "max.dist")

keepX <- tune_diablo$choice.keepX
final_diablo <- block.splsda(X = data, Y = Y_diablo, ncomp = ncomp, keepX = keepX)

# --- 4.4. Statistical Modeling of Correlated Pairs ---
message("Performing statistical modeling on high-correlation pairs...")
# Extract loadings from DIABLO model
snp_loads <- selectVar(final_diablo, block = "SNP", comp = 1)$SNP$name
gene_loads <- selectVar(final_diablo, block = "Gene", comp = 1)$Gene$name
micro_loads <- selectVar(final_diablo, block = "Microbiome", comp = 1)$Microbiome$name

# Prepare dataframes for modeling and plotting
vst_df <- assay(vst(dds, blind = FALSE))
clr_df <- clr(t(feature_table) + 1) %>% t()
snp_df <- t(snp_data)

# SNP -> Gene linear models
snp_gene_pairs <- expand.grid(Predictor = snp_loads, Outcome = gene_loads)
snp_gene_models <- apply(snp_gene_pairs, 1, function(pair) {
  formula <- as.formula(paste0("`", pair[2], "` ~ `", pair[1], "`"))
  df_model <- as.data.frame(t(rbind(vst_df, snp_df)))
  model <- lm(formula, data = df_model)
  summary(model)$coefficients[2, ]
})
snp_gene_res <- cbind(snp_gene_pairs, t(snp_gene_models))
colnames(snp_gene_res)[3:6] <- c("Estimate", "Std.Error", "t.value", "p.value")
snp_gene_res$p_adj <- p.adjust(snp_gene_res$p.value, method = "BH")
sig_snp_gene <- snp_gene_res %>% filter(p_adj < 0.05)

# Gene -> Microbiome linear models
gene_micro_pairs <- expand.grid(Predictor = gene_loads, Outcome = micro_loads)
gene_micro_models <- apply(gene_micro_pairs, 1, function(pair) {
  formula <- as.formula(paste0("`", pair[2], "` ~ `", pair[1], "`"))
  df_model <- as.data.frame(t(rbind(clr_df, vst_df)))
  model <- lm(formula, data = df_model)
  summary(model)$coefficients[2, ]
})
gene_micro_res <- cbind(gene_micro_pairs, t(gene_micro_models))
colnames(gene_micro_res)[3:6] <- c("Estimate", "Std.Error", "t.value", "p.value")
gene_micro_res$p_adj <- p.adjust(gene_micro_res$p.value, method = "BH")
sig_gene_micro <- gene_micro_res %>% filter(p_adj < 0.05)


# =============================================================================
# SECTION 5: SAVE RESULTS AND PLOTS
# =============================================================================

# --- 5.1. Save Data Tables ---
message("Saving result tables...")
list_of_datasets <- list("Phenotype" = phenotype,
                         "DEGs" = gene_res$deseq_res,
                         "ANCOMBC" = microbiome_res$ancom_res,
                         "sPLS_SNPs" = selected_snps,
                         "SNP_Gene_Associations" = sig_snp_gene,
                         "Gene_Microbe_Associations" = sig_gene_micro,
                         "DIABLO_loadings_SNP" = selectVar(final_diablo, block = 'SNP', comp = 1)$value,
                         "DIABLO_loadings_Gene" = selectVar(final_diablo, block = 'Gene', comp = 1)$value,
                         "DIABLO_loadings_Microbiome" = selectVar(final_diablo, block = 'Microbiome', comp = 1)$value
                         )
write.xlsx(list_of_datasets, file = file.path(results_folder, "multi_omics_analysis_results.xlsx"))

# --- 5.2. Save Figures ---
message("Saving plots...")
# DIABLO Plot
png(file.path(plots_folder, "DIABLO_plot.png"), width = 8, height = 8, units = "in", res = 300)
plotDiablo(final_diablo, ncomp = 1)
dev.off()

# Circos Plot
png(file.path(plots_folder, "DIABLO_circos_plot.png"), width = 10, height = 10, units = "in", res = 300)
circosPlot(final_diablo, cutoff = 0.7, line = TRUE,
           color.blocks= c('darkorchid', 'brown1', 'lightgreen'),
           color.cor = c("chocolate3","grey20"), size.labels = 1.5)
dev.off()

# Correlation matrix plot
png(file.path(plots_folder, "DIABLO_correlation_matrix.png"), width = 8, height = 8, units = "in", res = 300)
plotVarCor(final_diablo, var.names = FALSE,
           col = c("darkorchid", "brown1", "lightgreen"),
           cex = c(2,2,2))
dev.off()


# Saving Supplementary Figures (S1, S2)
if (exists("sig_snp_gene") && nrow(sig_snp_gene) > 0) {
    plots_s1 <- map(seq_len(nrow(sig_snp_gene)), ~ plot_snp_gene_box(sig_snp_gene[.x, ]$Outcome, sig_snp_gene[.x, ]$Predictor, sig_snp_gene[.x, ]$p_adj))
    figS1 <- wrap_plots(plots_s1, ncol = 4)
    ggsave(file.path(plots_folder, "FigureS1_SNP-Gene_all.png"), figS1, width = 12, height = 0.95 * ceiling(length(plots_s1) / 4) * 3, dpi = 300)
}

if (exists("sig_gene_micro") && nrow(sig_gene_micro) > 0) {
    plots_s2 <- map(seq_len(nrow(sig_gene_micro)), ~ plot_gene_micro_scatter(sig_gene_micro[.x, ]$Outcome, sig_gene_micro[.x, ]$Predictor, sig_gene_micro[.x, ]$p_adj))
    figS2 <- wrap_plots(plots_s2, ncol = 4)
    ggsave(file.path(plots_folder, "FigureS2_Gene-Microbe_all.png"), figS2, width = 12, height = 0.95 * ceiling(length(plots_s2) / 4) * 3, dpi = 300)
}


message("Analysis complete. All outputs are saved in: ", results_folder)

