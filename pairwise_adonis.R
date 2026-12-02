
library(tidyverse)
library(vegan)
library(devtools)
#install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")
library(pairwiseAdonis)

# Run pairwise adonis tests on the different levels.
# Looking for similar grasslands so we can lump
# together to better tet pH effect without confound of environment.

# Get data ready for adonis test:

df_r<-read.table("PATH_TO_DATA/coverm_relaxed_vOTU_table.tsv",
                 sep = "\t", header = T)

df_r2<-df_r %>%
  select( Contig, contains("Read.Count")) %>%
  rename_with(~ sub("_.*", "", .))

rownames(df_r2) <- df_r2[[1]]
df_r2 <- df_r2[ , -1]

df_r2_t <- t(as.matrix(df_r2))

# Link up with metadata then split (useful later on to have exact same order)

meta<-read.csv("PATH_TO_DATA/env_metadata.csv")

meta<-meta %>%
  rename( sample = run_acc_mg)

tmp_full<-df_r2_t %>%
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
match(rownames(abund_table), rownames(metadata))

####### Now run pairwise adonis.

pw_results<-pairwise.adonis2(
  abund_table ~ BH19,
  data = metadata,
  permutations = 999,
  method = "bray"
)


# Extract pairwise comparison results into one table
pw_table <- do.call(rbind, lapply(names(pw_results), function(nm) {
  
  # Skip the parent_call element
  if (nm == "parent_call") return(NULL)
  
  # Extract the first row (the actual PERMANOVA test)
  res <- pw_results[[nm]][1, ]
  
  # Return comparison name and statistics
  data.frame(
    Comparison = nm,
    Df = res$Df,
    F = res$F,
    R2 = res$R2,
    p_value = res$`Pr(>F)`
  )
}))

head(pw_table)

# Adjust p-values across all pairwise tests
pw_table$p_adjusted <- p.adjust(pw_table$p_value, method = "BH")

# View results
pw_table <- pw_table[order(pw_table$p_adjusted), ]
View(pw_table)

# Export results
#write.csv(pw_table, "PATH_TO_DATA/pairwise_PERMANOVA_habitat_results.csv", row.names = FALSE, quote = F)


######## And plot pH range between habitats:

meta %>%
  group_by( BH19) %>%
  mutate( mean_pH = mean(PH2019)) %>%
  ungroup() %>%
  mutate( BH19 = gsub(" ", "\n", BH19)) %>%
  ggplot(., aes( reorder(BH19, -mean_pH), PH2019))+
  geom_boxplot()+
  geom_jitter( width = 0.1)+
  theme_classic()+
  xlab("Broad Habitat Class")+
  ylab("pH")+
  theme( text = element_text( size = 15))


##### Ok, look at marginal effects

marg_perm <- adonis2(
  abund_table ~ BH19 + PH2019,
  data = metadata,
  permutations = 999,
  by = "marg",
  method = "bray"
)

marg_perm    

### Clean test is to look at just 2 grassland environments that
### totally overlap in their pH.

keep <- metadata$BH19 %in% c("Improved Grassland", "Neutral Grassland")

meta_sub <- droplevels(metadata[keep, ])
comm_sub <- abund_table[keep, , drop = FALSE]

all.equal(row.names(meta_sub), row.names(comm_sub))

adonis2(
  comm_sub ~ BH19 + PH2019,
  data = meta_sub,
  permutations = 999,
  by = "marg"
)
  






