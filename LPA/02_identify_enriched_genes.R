#' @title Step 2: Organ-Enrichment Identification
#' @description Maps LPA latent classes back to GTEx organs and applies 
#' thresholding to identify organ-enriched and cross-organ cooperative proteins.
#' @author [Your Name/Lab]

library(openxlsx)
library(dplyr)

# --- Configuration ---
LPA_RESULTS_DIR <- "results/lpa_outputs"
GTEx_ATTRIBUTES <- "data/GTEx_Analysis_v8_Annotations_SampleAttributesDS.csv"
OUTPUT_EXCEL <- "results/organ_enriched_genes_lpa.xlsx"

FC_THRESHOLD <- 150      # Fold Change threshold vs lowest class
CONSISTENCY_CUTOFF <- 0.95 # Require >= 95% samples in organ to be in 'High' class

# Define GTEx Tissue to Organ Mapping
organ_mapping <- list(
  Adipose_Tissue = c("Adipose - Subcutaneous", "Adipose - Visceral (Omentum)"),
  Artery = c("Artery - Aorta", "Artery - Coronary", "Artery - Tibial"),
  Brain = c("Brain - Amygdala", "Brain - Anterior cingulate cortex (BA24)", 
            "Brain - Caudate (basal ganglia)", "Brain - Cerebellar Hemisphere", 
            "Brain - Cerebellum", "Brain - Cortex", "Brain - Frontal Cortex (BA9)", 
            "Brain - Hippocampus", "Brain - Hypothalamus", "Brain - Nucleus accumbens (basal ganglia)", 
            "Brain - Putamen (basal ganglia)", "Brain - Spinal cord (cervical c-1)", 
            "Brain - Substantia nigra", "Nerve - Tibial"),
  Heart = c("Heart - Atrial Appendage", "Heart - Left Ventricle"),
  Immune_Tissue = c("Whole Blood", "Spleen", "Cells - EBV-transformed lymphocytes"),
  Intestine = c("Colon - Sigmoid", "Colon - Transverse", "Small Intestine - Terminal Ileum"),
  Kidney = c("Kidney - Cortex", "Kidney - Medulla"),
  Liver = c("Liver"),
  Lung = c("Lung"),
  Muscle = c("Muscle - Skeletal"),
  Pancreas = c("Pancreas")
)

# --- Logic ---
sample_info <- read.csv(GTEx_ATTRIBUTES, stringsAsFactors = FALSE) %>%
  select(SAMPID, SMTSD)

gene_dirs <- list.dirs(LPA_RESULTS_DIR, full.names = TRUE, recursive = FALSE)
system_names <- names(organ_mapping)
enriched_list <- setNames(vector("list", length(system_names)), system_names)

for (g_path in gene_dirs) {
  gene_name <- basename(g_path)
  fc_file <- file.path(g_path, "fold_change.csv")
  class_file <- file.path(g_path, "class.csv")
  
  if (!file.exists(fc_file) || !file.exists(class_file)) next
  
  # 1. Identify "High Expression" Classes
  # Comparison is made against Class 1 (the baseline/low class)
  fc_data <- read.csv(fc_file) %>%
    filter(Class1 == 1 | Class2 == 1)
  
  high_classes <- unique(c(
    fc_data$Class1[fc_data$Class2 == 1 & fc_data$FoldChange > FC_THRESHOLD],
    fc_data$Class2[fc_data$Class1 == 1 & fc_data$FoldChange > FC_THRESHOLD]
  ))
  
  if (length(high_classes) == 0) next
  
  # 2. Check Within-Organ Consistency
  class_data <- read.csv(class_file) %>%
    left_join(sample_info, by = c("Sample_ID" = "SAMPID")) %>%
    mutate(IsHigh = ifelse(Class %in% high_classes, 1, 0))
  
  for (organ in system_names) {
    organ_samples <- class_data %>% filter(SMTSD %in% organ_mapping[[organ]])
    if (nrow(organ_samples) == 0) next
    
    high_proportion <- sum(organ_samples$IsHigh) / nrow(organ_samples)
    
    # Enrichment Call
    if (high_proportion >= CONSISTENCY_CUTOFF) {
      enriched_list[[organ]] <- c(enriched_list[[organ]], gene_name)
    }
  }
}

# --- Save Results ---
max_len <- max(sapply(enriched_list, length))
final_df <- as.data.frame(lapply(enriched_list, function(x) c(x, rep(NA, max_len - length(x)))))
write.xlsx(final_df, OUTPUT_EXCEL)
message("Enrichment identification complete.")