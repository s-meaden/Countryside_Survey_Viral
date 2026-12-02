
library(tidyverse)

# Plot the beta diversity of different soil types for viral composition

# Species abundance table:

df<-read.table("~/PATH_TO_DATA/coverm_relaxed_vOTU_table.tsv",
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

meta<-read.csv("~/PATH_TO_DATA//env_metadata.csv")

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
meatdata<-metadata[,-1]

all.equal(row.names(abund_table), row.names(metadata))

# NMDS of results:

nmds <- vegan::metaMDS(abund_table, distance = "bray", k = 2, trymax = 100)

plot(nmds, type = "points", display = "species")
plot(nmds, type = "points", display = "sites")

# Plot pH effect

ggplot(nmds$points, aes(MDS1, MDS2))+
  geom_point( aes( color = metadata$PH2019))

# Plot pH surface
osf_out <- vegan::ordisurf(nmds ~ metadata$PH2019, plot = FALSE, scaling = 3)

# Taken from here: https://chrischizinski.github.io/rstats/ordisurf/
extract.xyz <- function(obj) {
  xy <- expand.grid(x = obj$grid$x, y = obj$grid$y)
  xyz <- cbind(xy, c(obj$grid$z))
  names(xyz) <- c("x", "y", "z")
  return(xyz)
}


contour.vals <- extract.xyz(obj = osf_out)
head(contour.vals)

str(osf_out)
head(osf_out)

osf_out$grid$z

colnames(contour.vals)<-c('NMDS1', 'NMDS2', 'z')

ord_data<-plot(nmds, "sites")
ord_df<-ord_data$sites

ord_df %>%
  as.data.frame() %>%
  mutate(sample = row.names(.)) %>%
  left_join(metadata, by = "sample") %>%
  ggplot(., aes(NMDS1, NMDS2))+
  geom_point( aes(color = PH2019), size = 3)+
  theme_classic()+
  scale_color_viridis_c( option = "mako")+
  stat_contour(aes(colour = ..level.., z = z), data = contour.vals)+
  theme(text = element_text(size = 15))

# How much variance do each of the metadata factors explain?

dist_mat <- vegan::vegdist(abund_table, method = "bray")

# Full model: Treatment + Time
adonis_res <- vegan::adonis2(dist_mat ~ PH2019 + LOI2019 +
                               BH19 + PM_hr + Intensity, data = metadata, 
                             permutations = 999, method = "bray", by = "term")

adonis_res

head(metadata)

### Convert to nicer looking table:
# Convert to a clean table
adonis_table <- adonis_res %>%
  as.data.frame() %>%
  rownames_to_column(var = "Term") %>%
  select(Term, Df, SumOfSqs, R2, F, `Pr(>F)`)

# Round numeric columns for presentation
adonis_table <- adonis_table %>%
  mutate(across(where(is.numeric), ~round(., 3)))

# Add significance stars
adonis_table <- adonis_table %>%
  mutate(Signif = case_when(
    `Pr(>F)` <= 0.001 ~ "***",
    `Pr(>F)` <= 0.01  ~ "**",
    `Pr(>F)` <= 0.05  ~ "*",
    `Pr(>F)` <= 0.1   ~ ".",
    TRUE              ~ ""
  ))

gt_tbl <- adonis_table %>%
  gt::gt() %>%
  gt::tab_header(title = "PERMANOVA Partial R² Table") %>%
  gt::tab_style(
    style = gt::cell_text(weight = "bold", color = "black"),
    locations = gt::cells_body(rows = Signif != "")
  )

#gt::gtsave(gt_tbl, "~/PATH_TO_SAVE/adonis_table_rel_abund.pdf")

####### Plot the other factors:

plot(nmds, type = "n") 

# Add site points colored by group
points(vegan::scores(nmds, display = "sites"), 
       pch = 21, 
       bg = as.numeric(metadata$BH19), 
       cex = 1.5)


ellipses <- vegan::ordiellipse(nmds, groups = metadata$BH19, display = "sites", 
                               kind = "se", conf = 0.95)

# Just plot with default ggplot
palette10 <- RColorBrewer::brewer.pal(10, "Paired")

ord_df %>%
  as.data.frame() %>%
  mutate(sample = row.names(.)) %>%
  left_join(metadata, by = "sample") %>%
  ggplot(., aes(NMDS1, NMDS2))+
  geom_point( aes(color = BH19), size = 3)+
  stat_ellipse(level = 0.95, aes(color = BH19), linetype = "dashed") + 
  theme_classic()+
  theme(text = element_text(size = 15))+
  scale_color_manual(values = palette10)

# And the PMhr
palette18 <- RColorBrewer::brewer.pal(18, "Paired")

table(metadata$PM_hr)

ord_df %>%
  as.data.frame() %>%
  mutate(sample = row.names(.)) %>%
  left_join(metadata, by = "sample") %>%
  mutate( PM_hr = case_when( PM_hr == "DIAMICTON" ~ "DIAMICTON",
                             PM_hr == "CHALK" ~ "CHALK",
                             PM_hr == "MUDSTONE" ~ "MUDSTONE",
                             TRUE ~ "OTHER")) %>%
  ggplot(., aes(NMDS1, NMDS2))+
  geom_point( aes(color = PM_hr), size = 3)+
  stat_ellipse(level = 0.95, aes(color = PM_hr), linetype = "dashed") + 
  theme_classic()+
  theme(text = element_text(size = 15))+
  scale_color_manual(values = palette10)


# And loss on ingnition:

# Plot LOI surface
LOI_osf <- vegan::ordisurf(nmds ~ metadata$LOI2019, plot = FALSE, scaling = 3)

LOI.contour.vals <- extract.xyz(obj = LOI_osf)
head(LOI.contour.vals)

colnames(LOI.contour.vals)<-c('NMDS1', 'NMDS2', 'z')

ord_data<-plot(nmds, "sites")
ord_df<-ord_data$sites

ord_df %>%
  as.data.frame() %>%
  mutate(sample = row.names(.)) %>%
  left_join(metadata, by = "sample") %>%
  ggplot(., aes(NMDS1, NMDS2))+
  geom_point( aes(color = LOI2019), size = 3)+
  theme_classic()+
  scale_color_viridis_c( option = "inferno")+
  stat_contour(aes(colour = ..level.., z = z), data = LOI.contour.vals)+
  theme(text = element_text(size = 15))


### Plot habitat specific phages (species NMDS plot)

# Extract species scores
species_scores <- as.data.frame(vegan::scores(nmds, display = "species"))
species_scores$species <- rownames(species_scores)

# Colour by which environment each pahge is most abundant in:

tmp2<-cbind.data.frame(metadata$BH19, abund_table)

names(tmp2)

phage_max_samp<-tmp2 %>%
  mutate( species = rownames(.)) %>%
  reshape2::melt( id.vars = c("species", "metadata$BH19")) %>%
  group_by(variable) %>%
  slice_max(order_by = value, n = 1) %>%
  ungroup() %>%
  arrange( -value) %>%
  select(`metadata$BH19`, variable, value) %>%
  rename( BH19 = `metadata$BH19`, species = variable)

# Plot species in NMDS space

palette10 <- RColorBrewer::brewer.pal(10, "Paired")

species_scores %>%
  left_join( phage_max_samp, by = "species") %>%
  ggplot(., aes(x = NMDS1, y = NMDS2)) +
  geom_point( aes(color = BH19, alpha = value), size = 1) +
  theme_classic()+
  scale_color_manual( values = palette10)+
  labs( alpha = "Read\nCount")

species_scores %>%
  left_join( phage_max_samp, by = "species") %>%
  ggplot(., aes(x = NMDS1, y = NMDS2)) +
  geom_point( aes(color = BH19), size = 1) +
  theme_classic()+
  scale_color_manual( values = palette10)+
  labs( alpha = "Read\nCount")