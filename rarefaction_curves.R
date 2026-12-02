
library(tidyverse)
library(vegan)

# Use the count data for viral sequences to 
# plot rarefaction curves

# Set as non-scientific notation globally
options(scipen = 999) 

# Focus on just the high quality viral sequences first.
# Use the read count metric (not coverage etc)

df<-read.table("PATH_TO_DATA/coverm_stringent_vOTU_table.tsv",
               sep = "\t", header = T)

df2<-df %>%
  select( Contig, contains("Read.Count")) %>%
  rename_with(~ sub("_.*", "", .))

rownames(df2) <- df2[[1]]
df2 <- df2[ , -1]

df2_t <- t(as.matrix(df2))

# Check everything is numeric
table(sapply(df2_t, class))

rarecurve(df2_t, 
          step = 1000,     # number of reads per step (adjust as needed)
          sample = min(rowSums(df2_t)),  # rarefy to the smallest sample size
          col = "blue", 
          label = FALSE)

# Extract values and plot in GGplot

mode(df2_t) <- "numeric"   # force numeric type

# Compute rarefaction curves without plotting
rare_list <- rarecurve(df2_t, step = 1000, label = FALSE)

# Assign sample names if missing
if (is.null(names(rare_list))) names(rare_list) <- rownames(df2_t)

# Convert to tidy data frame
rare_df <- map_dfr(names(rare_list), function(sample_name) {
  vec <- rare_list[[sample_name]]
  n_steps <- length(vec)
  
  # Compute depths manually: rarecurve counts in 'step' increments
  depth_vals <- seq(1, n_steps * 1000, by = 1000)[1:n_steps]
  
  data.frame(
    Sample = sample_name,
    Depth = depth_vals,
    Count = as.numeric(vec)
  )
})

head(rare_df)

# Plot:

a<-ggplot(rare_df, aes( Depth, Count))+
  geom_line(aes( group = Sample))+
  scale_x_sqrt()+
  theme_classic()+
  xlab("Mapped Read Count")+
  ylab("Viral Contig Count")+
  theme( text = element_text(size = 15))

# Repeat for the relaxed dataset i.e. looser filters for viral classification

df_r<-read.table("PATH_TO_DATA/coverm_relaxed_vOTU_table.tsv",
               sep = "\t", header = T)

df_r2<-df_r %>%
  select( Contig, contains("Read.Count")) %>%
  rename_with(~ sub("_.*", "", .))

rownames(df_r2) <- df_r2[[1]]
df_r2 <- df_r2[ , -1]

df_r2_t <- t(as.matrix(df_r2))

# Check everythin is numeric
table(sapply(df_r2_t, class))

rarecurve(df_r2_t, 
          step = 1000,     # number of reads per step (adjust as needed)
          sample = min(rowSums(df_r2_t)),  # rarefy to the smallest sample size
          col = "blue", 
          label = FALSE)

# Extract values and plot in GGplot

mode(df_r2_t) <- "numeric"   # force numeric type

# Compute rarefaction curves without plotting
rare_list_2 <- rarecurve(df_r2_t, step = 1000, label = FALSE)

# Assign sample names if missing
if (is.null(names(rare_list_2))) names(rare_list_2) <- rownames(df_r2_t)

# Convert to tidy data frame
rare_df_2 <- map_dfr(names(rare_list_2), function(sample_name) {
  vec <- rare_list_2[[sample_name]]
  n_steps <- length(vec)
  
  # Compute depths manually: rarecurve counts in 'step' increments
  depth_vals <- seq(1, n_steps * 1000, by = 1000)[1:n_steps]
  
  data.frame(
    Sample = sample_name,
    Depth = depth_vals,
    Count = as.numeric(vec)
  )
})

head(rare_df_2)
head(rare_df)

# Plot:

b<-ggplot(rare_df_2, aes( Depth, Count))+
  geom_line(aes( group = Sample))+
  scale_x_sqrt()+
  theme_classic()+
  xlab("Mapped Read Count")+
  ylab("Viral Contig Count")+
  theme( text = element_text(size = 15))

cowplot::plot_grid(a, b)