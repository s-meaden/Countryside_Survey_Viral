# functional_DE_seq.R
# Functional differential abundance analysis of viral KO annotations

library(tidyverse)
library(DESeq2)
library(plotly)
library(KEGGREST)

# -----------------------------------------------------------------------------
# 1. Load and Clean Annotations
# -----------------------------------------------------------------------------

# Read in annotations from kofam
kof <- read_tsv(
  "~/PATH_TO_DRAM_OUTPUT_FILES/med_high_comp_vir_raw-annotations.tsv",
  col_names = TRUE,
  quote = ""
) %>%
  filter(!is.na(kofam_id))

# Normalize for gene density per scaffold
kof_clean <- kof %>%
  group_by(scaffold) %>%
  mutate(n_KOs = n()) %>%
  ungroup()

# Extract annotation map
annos <- kof_clean %>%
  select(kofam_id, kofam_description) %>%
  distinct()


# -----------------------------------------------------------------------------
# 2. Load and Process vOTU Counts
# -----------------------------------------------------------------------------

# Read in vOTU count table
df <- read.table(
  "~/PATH_TO_vOTU_TABLE/coverm_relaxed_vOTU_table.tsv",
  sep = "\t",
  header = TRUE
)

# Clean up column names and convert to long format
votu_long <- df %>%
  select(Contig, contains("Read.Count")) %>%
  rename_with(~ sub("_.*", "", .)) %>%
  column_to_rownames("Contig") %>%
  rownames_to_column("scaffold") %>%
  pivot_longer(-scaffold, names_to = "sample", values_to = "count")


# -----------------------------------------------------------------------------
# 3. Aggregate Counts to KO Level
# -----------------------------------------------------------------------------

full_df <- votu_long %>%
  inner_join(kof_clean, by = "scaffold")

ko_table <- full_df %>%
  group_by(kofam_id, sample) %>%
  summarise(count = sum(count), .groups = "drop") %>%
  pivot_wider(names_from = sample, values_from = count, values_fill = 0)

# Convert to count matrix
ko_mat <- ko_table %>%
  column_to_rownames("kofam_id") %>%
  as.matrix()

# Filter low-abundance KOs (>=10 reads in >=3 samples)
keep <- rowSums(ko_mat >= 10) >= 3
ko_mat_filt <- ko_mat[keep, ]


# -----------------------------------------------------------------------------
# 4. Load Metadata
# -----------------------------------------------------------------------------

metadata <- read.csv(
  "~/PATH_TO_METADATA/env_metadata.csv",
  header = TRUE
) %>%
  mutate(BH19 = gsub(" ", "_", BH19)) %>%
  column_to_rownames("run_acc_mg")


# -----------------------------------------------------------------------------
# 5. Differential Abundance Analysis (Primary Model)
# -----------------------------------------------------------------------------

# Align metadata with filtered count matrix
meta_filt <- metadata[colnames(ko_mat_filt), ]
stopifnot(all(rownames(meta_filt) == colnames(ko_mat_filt)))

dds <- DESeqDataSetFromMatrix(
  countData = ko_mat_filt,
  colData   = meta_filt,
  design    = ~ BH19
)

# Remove zero-count samples and non-expressed features
dds <- dds[, colSums(counts(dds)) > 0]
dds <- dds[rowSums(counts(dds)) > 0, ]

# Assign library size factors manually
lib_sizes <- colSums(counts(dds))
sizeFactors(dds) <- lib_sizes / mean(lib_sizes)

# Run DESeq2 pipeline
dds <- DESeq(dds, fitType = "local")


# -----------------------------------------------------------------------------
# 6. One-vs-All Soil Enriched Contrasts (Loop)
# -----------------------------------------------------------------------------

# Align metadata with complete count matrix
meta_full <- metadata[colnames(ko_mat), ]
stopifnot(all(rownames(meta_full) == colnames(ko_mat)))

soil_types <- unique(meta_full$BH19)
results_list <- list()

for (soil in soil_types) {
  
  # Define target vs background contrast explicitly as a factor
  meta_loop <- meta_full %>%
    mutate(Contrast = factor(
      ifelse(BH19 == soil, soil, "Background"),
      levels = c("Background", soil)
    ))
  
  dds_loop <- DESeqDataSetFromMatrix(
    countData = ko_mat,
    colData   = meta_loop,
    design    = ~ Contrast
  )
  
  # Filter low-count features and non-zero samples
  dds_loop <- dds_loop[, colSums(counts(dds_loop)) > 0]
  dds_loop <- dds_loop[rowSums(counts(dds_loop)) > 10, ]
  
  # Set size factors manually to handle zero-count rows
  lib_sizes <- colSums(counts(dds_loop))
  sizeFactors(dds_loop) <- lib_sizes / mean(lib_sizes)
  
  # Run DESeq2
  dds_loop <- DESeq(dds_loop, fitType = "local")
  
  # Extract and store result
  results_list[[soil]] <- results(dds_loop, contrast = c("Contrast", soil, "Background"))
}

# Make multi pnal volcano plot:

results_list[[soil]]

volcano_df <- bind_rows(
  lapply(names(results_list), function(soil) {
    df <- as.data.frame(results_list[[soil]])
    df$kofam_id <- rownames(df)
    df$Soil <- soil
    df
  })
)

volcano_df <- na.omit(volcano_df)

volcano_df <- volcano_df %>%
  mutate(Signif = case_when(
    padj < 0.05 & log2FoldChange > 1  ~ "Up",
    padj < 0.05 & log2FoldChange < -1 ~ "Down",
    TRUE ~ "NS"
  ))

# Make table:
sig_functions_vs_background<-volcano_df %>%
  filter( padj <= 0.05)

dim(sig_functions_vs_background)

tmp<-sig_functions_vs_background %>%
  #filter( Signif == "Up") %>%
  arrange( log2FoldChange)

# Collapse into pathways:

head(tmp)

# Collect link data for ko terms and pathways: 

ko2path <- keggLink("pathway", "ko")

ko_path_df <- data.frame(
  kofam_id = sub("ko:", "", names(ko2path)),
  pathway  = sub("path:", "", ko2path)
)

# Join up with the over-represented KO terms
pathways <- tmp %>%
  left_join(ko_path_df, by = "kofam_id", relationship = 'many-to-many')

# Collect descriptive annotation:
pathways<-pathways %>%
  left_join( annos, by = "kofam_id")

pathways %>%
  head()

path_cleaned <- pathways %>%
  # 1. Clean up pathway redundancy (keep 'map' prefixes, label NAs as 'Unassigned')
  mutate(
    pathway_clean = case_when(
      is.na(pathway) ~ "Unassigned",
      str_starts(pathway, "ko") ~ NA_character_, # Drop redundant 'ko' prefixes
      TRUE ~ pathway
    )
  ) %>%
  filter(!is.na(pathway_clean)) %>%
  
  # 2. Handle duplicates if the same KO-pathway appears multiple times
  distinct(kofam_id, Soil, pathway_clean, .keep_all = TRUE) %>%
  
  # Removed weird p-value transformation Gemini did for some reason.
  
  # 4. Create a clean label combining KO description & pathway ID
  mutate(feature_label = if_else(
    pathway_clean == "Unassigned",
    kofam_description,
    paste0(kofam_description, " (", pathway_clean, ")")
  ))

##### Make plot:
# Need to average out the the logfold change for pathways that share 
# the same kofam_description:

path_summary<-path_cleaned %>%
  select(baseMean, log2FoldChange, padj, kofam_id, Soil, pathway_clean, kofam_description) %>%
  group_by( Soil, kofam_description) %>%
  summarise( FC = mean(log2FoldChange))

# Now plot

ggplot(path_summary, aes(x = Soil, y = reorder(kofam_description, FC))) +
  # Draw bubbles
  geom_point(aes(size = FC, color = FC), alpha = 0.65) +
  
  # Color scale for enrichment magnitude
  scale_color_viridis_c( option = "plasma")+
  facet_wrap( ~Soil, scales = "free_y")

#### Too crowded:
path_summary %>%
  # 1. Wrap long descriptions onto multiple lines (e.g., max 40 characters per line)
  mutate(kofam_desc_wrap = str_wrap(kofam_description, width = 40)) %>%
  ggplot(aes(x = Soil, y = reorder(kofam_desc_wrap, FC))) +
  geom_point(aes(size = FC, color = FC), alpha = 0.65) +
  scale_color_viridis_c(option = "plasma") +
  theme_minimal() +
  theme(
    # 2. Reduce font size and line spacing for Y-axis text
    axis.text.y = element_text(size = 7, lineheight = 0.8),
    # 3. Add subtle horizontal grid lines to keep rows readable
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.2)
  ) +
  labs(y = "KEGG Description")

##### Save outputs:

write.csv(path_summary, "~/DATA/DESeq_output_BH19_vs_background_MED_HIGH_COMP_CONTIGS.csv",
          quote = F, row.names = F)
