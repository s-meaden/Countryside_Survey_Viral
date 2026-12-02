
library(tidyverse)
library(indicspecies)
library(vegan)
library(ggrepel)

# Assess distribution of defence systems across habitats

# First need to link up the contig read recruitment data to the defence systems data.

ds<-read.csv("~/PATH_TO_PADLOC_OUTPUTS_COMBINED/padloc_master.csv")

# Tidy up

ds<-ds %>%
  select( seqid, system, target.name)

# Summarise info:
# How many defences etc on each contig, average etc

ds %>%
  group_by( seqid, system) %>%
  tally() %>%
  arrange(-n) %>%
  head(n = 20)

# Pull out example:
ds %>%
  filter( seqid == "k137_11055701") %>%
  head()

# So multiple genes from the same system. Collapse data into system counts only
# rather than gene counts (i.e. collapse multi-gene systems into singles).

ds_distinct<-ds %>%
  distinct(seqid, system)

# And how many system types does each contig carry?

ds_distinct %>%
  group_by(seqid) %>%
  tally() %>%
  arrange( -n) %>%
  summarise( min = min(n), max = max(n), median = median(n), mean = mean(n)) %>%
  head()

length(unique(ds$seqid))

# Ok, most contigs only carry a single system. Won't blow up file size when combining.

# write.csv(ds_distinct, "OUTPUT_PATH/padloc_contigs_distinct.csv",
#          quote = F, row.names = F)

############# Ecological analysis.

# Species abundance table:

df<-read.table("PATH_TO_MAPPING_DATA/CS2019_padloc_count.tsv",
               sep = "\t", header = T)

head(df)

df2<-df %>%
  select( Contig, contains("Read.Count")) %>%
  rename_with(~ sub("_.*", "", .))

rownames(df2) <- df2[,1]
df2 <- df2[,-1]
# Transpose so sites = rows
df2_t <- t(df2)

head(df2_t)

# Repeating analysis with relative abundance instead of read count.

rel_abund <- df2_t / rowSums(df2_t)

# Link up with metadata then split (useful later on to have exact same order)

meta<-read.csv("~/PATH_TO_DATA/env_metadata.csv")

meta<-meta %>%
  rename( sample = run_acc_mg)

tmp_full<-rel_abund %>%
  as.data.frame() %>%
  mutate( sample = row.names(.)) %>%
  left_join(meta, by = "sample")

dim(tmp_full)

# Abundance table

names(tmp_full)[90209]
abund_table<-(tmp_full)[0:90209]  # Intentional overlap as keep for making sure row names are lined up between datasets.
metadata<-(tmp_full)[90209:90233]

row.names(abund_table)<-abund_table$sample
abund_table<-abund_table[,-90209] # Then trim off sample name

row.names(metadata)<-metadata$sample
metadata<-metadata[,-1]

all.equal(row.names(abund_table), row.names(metadata))

# Now link up with defence system names:

head(abund_table)
str(abund_table)
str(ds_distinct)

# Filter ds_distinct to seqids present in abund_table
ds_sub <- ds_distinct[ds_distinct$seqid %in% colnames(abund_table), ]

# Subset abund_table using the seqid vector (duplicates columns automatically where needed)
abund_renamed <- abund_table[, ds_sub$seqid]

# Assign new combined column names
colnames(abund_renamed) <- paste(ds_sub$seqid, ds_sub$system, sep = "_")

# Calculate counts per system

abund_by_system <- abund_renamed %>%
  rownames_to_column("sample_id") %>%
  pivot_longer(-sample_id, names_to = "target", values_to = "reads") %>%
  mutate(system = rep(ds_sub$system, times = nrow(abund_renamed))) %>%
  group_by(sample_id, system) %>%
  summarise(total_reads = sum(reads), .groups = "drop") %>%
  pivot_wider(names_from = system, values_from = total_reads)

# Sanity check one of these values.

# Lamassu_Family in ERR12916192 should be: 0.0054955493

tmp<-ds_distinct %>%
  filter( system == "Lamassu_Family") %>%
  rename( variable = seqid)

abund_table["ERR12916192",] %>%
  reshape2::melt() %>%
  inner_join( tmp, by = "variable") %>%
  summarise(total_abundance = sum(value, na.rm = TRUE))

#  total_abundance
#     0.005495549

########## Plot systems per sample etc:

# Assess if any systems are enriched in specific habitats:

# Get data into correct order:
# 1. Standardize metadata sample IDs from row names
meta_df <- metadata %>%
  rownames_to_column("sample_id")

# 2. Extract intersecting samples present in both datasets
common_samples <- intersect(abund_by_system$sample_id, meta_df$sample_id)

# 3. Filter and align row ordering identically across datasets
meta_aligned <- meta_df %>%
  filter(sample_id %in% common_samples) %>%
  slice(match(common_samples, sample_id)) %>%
  mutate(BH19 = as.factor(BH19)) %>%
  column_to_rownames("sample_id")

abund_mat <- abund_by_system %>%
  filter(sample_id %in% common_samples) %>%
  slice(match(common_samples, sample_id)) %>%
  column_to_rownames("sample_id") %>%
  as.matrix()

######## Indicator analysis

indval_res <- multipatt(
  x = abund_mat,
  cluster = meta_aligned$BH19,
  func = "IndVal.g",
  duleg = TRUE,
  control = how(nperm = 999)
)

# Extract summary table of significant indicators
indicator_analysis_summary<-summary(indval_res, indvalcomp = TRUE, p.value = 0.05)

#write.csv( indicator_analysis_summary, "PATH_TO_OUTPUT/indicator_analysis_summary.csv",
#           row.names = F, quote = F)

mean(indicator_analysis_summary)

######## And PCA style analysis:

permanova_res <- adonis2(
  abund_mat ~ BH19 + PH2019 + LOI2019,
  data = meta_aligned,
  method = "bray",
  permutations = 999,
  by = "margin"
)

print(permanova_res)

write.table(as.data.frame(permanova_res), pipe("pbcopy"), sep = "\t", col.names = NA)

head(meta)


### And make an NMDS plot:

# 1. Run Non-metric Multidimensional Scaling (NMDS) on Bray-Curtis distances
set.seed(42)
nmds <- metaMDS(abund_mat, distance = "bray", k = 2, trymax = 100)

# 2. Fit defense system vectors to the NMDS ordination
vf <- envfit(nmds, abund_mat, permutations = 999)

# 3. Extract sample coordinates and combine with metadata
sample_scores <- as.data.frame(scores(nmds, display = "sites")) %>%
  rownames_to_column("sample_id") %>%
  inner_join(meta_aligned %>% rownames_to_column("sample_id"), by = "sample_id")

# 4. Extract vector coordinates for defense systems and filter by significance
mult <- ordiArrowMul(vf) # Calculate optimal vector scaling factor for plotting

vector_scores <- as.data.frame(scores(vf, display = "vectors")) %>%
  rownames_to_column("defense_system") %>%
  mutate(
    p_val = vf$vectors$pvals,
    r2 = vf$vectors$r,
    NMDS1 = NMDS1 * mult,
    NMDS2 = NMDS2 * mult
  ) %>%
  filter(p_val <= 0.05) # Filter for significant defense system loadings

# 5. Generate ggplot
ggplot() +
  # Loading arrows for significant defense systems
  #geom_segment(
  #  data = vector_scores,
  #  aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
  #  arrow = arrow(length = unit(0.2, "cm")),
  #  color = "grey20",
  #  linewidth = 0.6
  #) +
  # Defense system labels
  #geom_text_repel(
  #  data = vector_scores,
  #  aes(x = NMDS1, y = NMDS2, label = defense_system),
  #  color = "black",
  #  fontface = "bold",
  #  size = 3.5
  #) +
  #scale_color_brewer(palette = "Set2", name = "Habitat (BH19)") +
  scale_color_viridis_d(option = "turbo", name = "Habitat (BH19)")+
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())+
  # Sample points colored by habitat
  geom_point(data = sample_scores, aes(x = NMDS1, y = NMDS2, color = BH19), size = 2.5, alpha = 0.8) +
  # 95% Confidence ellipses per habitat group
  stat_ellipse(data = sample_scores, aes(x = NMDS1, y = NMDS2, color = BH19), level = 0.95, linetype = 2)

