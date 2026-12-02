
library(tidyverse)
library(indicspecies)
library(vegan)

# Indicator analysis to predict broad habitat use

# Species abundance table:

df<-read.table("PATH_TO_DATA/coverm_relaxed_vOTU_table.tsv",
               sep = "\t", header = T)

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

meta<-read.csv("PATH_TO_DATA/env_metadata.csv")

meta<-meta %>%
  rename( sample = run_acc_mg)

tmp_full<-rel_abund %>%
  as.data.frame() %>%
  mutate( sample = row.names(.)) %>%
  left_join(meta, by = "sample")

names(tmp_full)[58546:58570]

# Abundance table
abund_table<-(tmp_full)[0:58546]
metadata<-(tmp_full)[58546:58570]

row.names(abund_table)<-abund_table$sample
abund_table<-abund_table[,-58546]

row.names(metadata)<-metadata$sample
metadata<-metadata[,-1]

all.equal(row.names(abund_table), row.names(metadata))

######## Now run indicator analysis

group <- metadata$BH19

ind_analysis <- multipatt(abund_table, group, func = "IndVal.g", duleg = TRUE, control = how(nperm = 999))

ind_analysis
summary(ind_analysis)
str(ind_analysis)

# Parse into dataframe.

ind_df<-ind_analysis$sign %>%
  as.data.frame() %>%
  rownames_to_column(var = "species") %>%
  as_tibble() %>%
  arrange(p.value)

ind_df %>%
  reshape2::melt(id.var = c("species","index", "stat", "p.value")) %>%
  rename( BH19 = variable) %>%
  mutate( BH19 = gsub("^s.", "", BH19)) %>%
  filter( value == 1) %>%
  ggplot(., aes(p.value))+
  geom_histogram( fill = "gray", color = "black")+
  facet_wrap( ~BH19)+
  geom_vline( xintercept = 0.05, linetype = "dashed")+
  theme_classic()

# Plot numbers of significant predictors per site.

# Some habitats only have a few samples. Remove any with < 4.
metadata %>%
  group_by(BH19) %>%
  tally()

drops<-c('Bracken', 'Dwarf Shrub Heath')

ind_df %>%
  reshape2::melt(id.var = c("species","index", "stat", "p.value")) %>%
  rename( BH19 = variable) %>%
  mutate( BH19 = gsub("^s.", "", BH19)) %>%
  filter( p.value < 0.05 & value == 1) %>%
  filter( !BH19 %in% drops) %>%
  group_by( BH19) %>%
  tally() %>%
  mutate( BH19 = gsub(" ", "\n", BH19)) %>%
  ggplot(., aes(reorder(BH19, -n), n))+
  geom_bar( stat = "identity")+
  xlab("BH19")
  
#  No markers for Neutral Grassland.

head(ind_df)

ind_df %>%
  select( species, 's.Neutral Grassland', index, stat, p.value) %>%
  filter( 2 == 1) %>%
  head()

# No species identified
# Inspected ind_df and there are no significant associations.

# Get figures for manuscript:
ind_df %>%
  reshape2::melt(id.var = c("species","index", "stat", "p.value")) %>%
  rename( BH19 = variable) %>%
  mutate( BH19 = gsub("^s.", "", BH19)) %>%
  filter( p.value < 0.05 & value == 1) %>%
  filter( !BH19 %in% drops) %>%
  group_by( BH19) %>%
  tally() %>%
  mutate( BH19 = gsub(" ", "\n", BH19))

# Plot NMDS with sig indicators overlaid as arrows:

sig_species <- ind_df %>%
  filter(p.value < 0.05) %>%
  pull(species)

length(sig_species)

# Fit indicators:

dim(rel_abund)
rel_abund_ind<-rel_abund[, sig_species, drop = FALSE]
dim(rel_abund_ind)
head(rel_abund_ind)
row.names(rel_abund_ind)

# Make NMDS at site level
nmds <- metaMDS(abund_table, distance = "bray", k = 2, trymax = 100)

# Extract fits from signficant indicator species
fit <- envfit(nmds, rel_abund_ind, permutations = 100)

# Extract arrows info
arrows_df <- as.data.frame(scores(fit, display = "vectors"))
arrows_df$species <- rownames(arrows_df)


# Re-extract
indval_df <- as.data.frame(ind_analysis$sign)
indval_df$species <- rownames(indval_df)

# Keep only significant indicators
sig_ind <- indval_df %>% filter(p.value < 0.05)

# Identify which group each species is associated with
group_cols <- grep("^s\\.", colnames(sig_ind), value = TRUE)
sig_ind$habitat <- apply(sig_ind[, group_cols], 1, function(x) {
  paste(names(x)[which(x == 1)], collapse = "+")
})

sig_species <- sig_ind$species


# Add IndVal and habitat info
arrows_df <- arrows_df %>%
  left_join(sig_ind %>% select(species, stat, habitat), by = "species") %>%
  rename(xend = NMDS1, yend = NMDS2) %>%
  mutate(xstart = 0, ystart = 0)

# Scale arrows by IndVal
arrows_df <- arrows_df %>%
  mutate(xend = xend * stat,
         yend = yend * stat) %>%
  mutate( BH19 = gsub("^s.", "", habitat))

# Extract sites NMDS info:
sites_df <- as.data.frame(scores(nmds, display = "sites"))
sites_df$site <- rownames(sites_df)
sites_df$group <- group

# Make Plot:

palette10 <- RColorBrewer::brewer.pal(10, "Paired")

ggplot() +
  # Arrows
  geom_segment(data = arrows_df,
               aes(x = xstart, y = ystart, xend = xend * 10, yend = yend * 10, color = BH19),
               arrow = arrow(length = unit(0.1, "cm")), size = 1,
               alpha = 0.1) +
  # Sites
  geom_point(data = sites_df, aes(x = NMDS1, y = NMDS2, color = group), size = 3) +
  theme_classic() +
  labs(x = "NMDS1", y = "NMDS2", color = "Habitat/Group") +
  theme(legend.position = "right")+
  scale_color_manual( values = palette10)+
  theme(text = element_text(size = 15))





