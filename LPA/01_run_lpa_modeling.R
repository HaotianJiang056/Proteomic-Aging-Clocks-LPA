#' @title Step 1: Latent Profile Analysis (LPA) Modeling
#' @description Performs Gaussian Mixture Modeling (LPA) on GTEx expression data 
#' to identify latent expression classes for specific genes.
#' @author [Your Name/Lab]

# Load required libraries
library(mclust)
library(dplyr)
library(boot)
library(parallel)

# --- Configuration ---
INPUT_GTEX_TPM <- "data/gtex_tpm_matrix.gct"  # Path to GTEx v8 TPM data
INPUT_GENE_LIST <- "data/target_genes.csv"     # CSV containing a column 'gene'
OUTPUT_BASE_DIR <- "results/lpa_outputs"       # Directory for per-gene results
N_CORES <- parallel::detectCores() - 1         # Parallel processing
SET_SEED <- 123

# Create output directory
if (!dir.exists(OUTPUT_BASE_DIR)) dir.create(OUTPUT_BASE_DIR, recursive = TRUE)

# --- Data Loading ---
message("Loading GTEx expression matrix...")
gtex_data <- read.table(INPUT_GTEX_TPM, header = TRUE, sep = "\t", skip = 2, 
                        check.names = FALSE, stringsAsFactors = FALSE)

gene_list <- read.csv(INPUT_GENE_LIST, stringsAsFactors = FALSE)
target_genes <- gene_list$gene
message(sprintf("Total genes to process: %d", length(target_genes)))

# --- Processing Function ---
process_single_gene <- function(gene_id) {
  tryCatch({
    if (!gene_id %in% gtex_data[, 1]) {
      return(data.frame(gene = gene_id, status = "Not Found"))
    }
    
    # Setup gene-specific directory
    gene_dir <- file.path(OUTPUT_BASE_DIR, gene_id)
    dir.create(gene_dir, showWarnings = FALSE, recursive = TRUE)
    
    # 1. Extract and Scale Expression Data
    # Column 1: ID, Column 2: Name. Expression starts from Column 3.
    expr_raw <- as.numeric(gtex_data[which(gtex_data[, 1] == gene_id), -c(1, 2)])
    expr_scaled <- scale(expr_raw)
    sample_ids <- colnames(gtex_data)[-c(1, 2)]
    
    # 2. Run Latent Profile Analysis (LPA)
    # Testing classes G=1 to 10 with ellipsoidal, varying variance (V)
    set.seed(SET_SEED)
    lpa_model <- Mclust(expr_scaled, G = 1:10, modelNames = "V", verbose = FALSE)
    
    # 3. Save Classification Results
    class_results <- data.frame(
      Sample_ID = sample_ids,
      Expression = expr_raw,
      Class = lpa_model$classification
    )
    write.csv(class_results, file.path(gene_dir, "class.csv"), row.names = FALSE)
    
    # 4. Fold Change Calculation with Bootstrapping
    all_classes <- sort(unique(lpa_model$classification))
    if (length(all_classes) > 1) {
      class_pairs <- combn(all_classes, 2, simplify = FALSE)
      
      fc_list <- lapply(class_pairs, function(pair) {
        c1 <- pair[1]; c2 <- pair[2]
        expr1 <- class_results$Expression[class_results$Class == c1]
        expr2 <- class_results$Expression[class_results$Class == c2]
        
        # Mean Fold Change
        fc_value <- mean(expr2) / (mean(expr1) + 1e-6) # Avoid division by zero
        
        # Bootstrap Confidence Intervals (R=1000)
        boot_mean <- function(data, indices) mean(data[indices])
        b1 <- boot(expr1, boot_mean, R = 1000)
        b2 <- boot(expr2, boot_mean, R = 1000)
        boot_ratio <- b2$t / (b1$t + 1e-6)
        ci <- quantile(boot_ratio, c(0.025, 0.975), na.rm = TRUE)
        
        data.frame(
          Class1 = c1, Class2 = c2,
          FoldChange = fc_value,
          CI_Lower = ci[1], CI_Upper = ci[2],
          SampleSize_C1 = length(expr1), SampleSize_C2 = length(expr2)
        )
      })
      
      fc_df <- do.call(rbind, fc_list)
      write.csv(fc_df, file.path(gene_dir, "fold_change.csv"), row.names = FALSE)
    }
    
    return(data.frame(gene = gene_id, status = "Success"))
    
  }, error = function(e) {
    return(data.frame(gene = gene_id, status = paste("Error:", e$message)))
  })
}

# --- Execution ---
message("Starting LPA processing...")
log_results <- lapply(target_genes, process_single_gene)
final_log <- do.call(rbind, log_results)
write.csv(final_log, "lpa_processing_log.csv", row.names = FALSE)
message("LPA Modeling complete.")