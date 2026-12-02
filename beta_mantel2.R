
library(tidyverse)
library(vegan)

# Generate Bray-Curtis tables for each. Enforce identical orders.
# Run Mantel tests at each phylogenetic level against virome beta-div

### Start with Genus:

gen<-read.csv("~/PATH_TO_DATA/genus_16S_otu_table.csv")

row.names(gen)<-gen[,1]
gen<-gen[,-1]


#### Read in viral OTU table:

df<-read.table("~/~/PATH_TO_DATA//coverm_relaxed_vOTU_table.tsv",
               sep = "\t", header = T)

df2<-df %>%
  select( Contig, contains("Read.Count")) %>%
  rename_with(~ sub("_.*", "", .))

rownames(df2) <- df2[,1]
df2 <- df2[,-1]
# Transpose so sites = rows
df2_t <- t(df2)

# Sites = row names

# Convert to relative abundance. As not rarefied (unlike the 16S data)

df2_t <- decostand(df2_t, method = "total")

# Find shared samples
common_samples <- intersect(rownames(gen), rownames(df2_t))

# Subset matrices
gen_filt <- gen[common_samples, , drop = FALSE]
vir_filt <- df2_t[common_samples, , drop = FALSE]

# Enforce identical order 
gen_filt <- gen_filt[order(rownames(gen_filt)), ]
vir_filt <- vir_filt[order(rownames(vir_filt)), ]

all.equal(row.names(gen_filt), row.names(vir_filt))

##### Collect Bray-Curtis scores:
?vegdist()
bray_dist <- vegdist(gen_filt, method = "bray")
bray_dist
vir_bray_dist <- vegdist(vir_filt, method = "bray")


str(bray_dist)

bray_dist %>%
  reshape2::melt(id.vars = "rownames") %>%
  head()

as.data.frame(bray_dist) %>%
  rownames_to_column("sample_1") %>%
  pivot_longer(
    -sample_1,
    names_to = "sample_2",
    values_to = "distance"
  ) %>%
  head()

##### Run Mantel test.

mantel_result <- mantel(bray_dist, vir_bray_dist, method = "spearman", permutations = 9999)

mantel_result

######## Repeat for other phylo levels:

phy<-read.csv("~~/PATH_TO_DATA//phylum_16S_otu_table.csv")

row.names(phy)<-phy[,1]
phy<-phy[,-1]

common_samples <- intersect(rownames(phy), rownames(df2_t))

# Subset matrices
phy_filt <- phy[common_samples, , drop = FALSE]
vir_filt <- df2_t[common_samples, , drop = FALSE]

# Enforce identical order 
phy_filt <- phy_filt[order(rownames(phy_filt)), ]
vir_filt <- vir_filt[order(rownames(vir_filt)), ]

all.equal(row.names(phy_filt), row.names(vir_filt))

phy_bray_dist <- vegdist(phy_filt, method = "bray")
vir_bray_dist <- vegdist(vir_filt, method = "bray")

mantel_result_phy <- mantel(phy_bray_dist, vir_bray_dist, method = "spearman", permutations = 9999)
mantel_result_phy

### Order
ord<-read.csv("~/PATH_TO_DATA//order_16S_otu_table.csv")

row.names(ord)<-ord[,1]
ord<-ord[,-1]

common_samples <- intersect(rownames(ord), rownames(df2_t))

# Subset matrices
ord_filt <- ord[common_samples, , drop = FALSE]
vir_filt <- df2_t[common_samples, , drop = FALSE]

# Enforce identical order 
ord_filt <- ord_filt[order(rownames(ord_filt)), ]
vir_filt <- vir_filt[order(rownames(vir_filt)), ]

all.equal(row.names(ord_filt), row.names(vir_filt))

ord_bray_dist <- vegdist(ord_filt, method = "bray")
vir_bray_dist <- vegdist(vir_filt, method = "bray")

mantel_result_ord <- mantel(ord_bray_dist, vir_bray_dist, method = "spearman", permutations = 9999)
mantel_result_ord

#### Family

fam<-read.csv("~/PATH_TO_DATA/family_16S_otu_table.csv")

row.names(fam)<-fam[,1]
fam<-fam[,-1]

common_samples <- intersect(rownames(fam), rownames(df2_t))

# Subset matrices
fam_filt <- fam[common_samples, , drop = FALSE]
vir_filt <- df2_t[common_samples, , drop = FALSE]

# Enforce identical order 
fam_filt <- fam_filt[order(rownames(fam_filt)), ]
vir_filt <- vir_filt[order(rownames(vir_filt)), ]

all.equal(row.names(fam_filt), row.names(vir_filt))

fam_bray_dist <- vegdist(fam_filt, method = "bray")
vir_bray_dist <- vegdist(vir_filt, method = "bray")

mantel_result_fam <- mantel(fam_bray_dist, vir_bray_dist, method = "spearman", permutations = 9999)
mantel_result_fam


### Class.

class<-read.csv("~/PATH_TO_DATA/class_16S_otu_table.csv")
head(class)

row.names(class)<-class[,1]
class<-class[,-1]

common_samples <- intersect(rownames(class), rownames(df2_t))

# Subset matrices
class_filt <- class[common_samples, , drop = FALSE]
vir_filt <- df2_t[common_samples, , drop = FALSE]

# Enforce identical order 
class_filt <- class_filt[order(rownames(class_filt)), ]
vir_filt <- vir_filt[order(rownames(vir_filt)), ]

all.equal(row.names(class_filt), row.names(vir_filt))

class_bray_dist <- vegdist(class_filt, method = "bray")
vir_bray_dist <- vegdist(vir_filt, method = "bray")

mantel_result_class <- mantel(class_bray_dist, vir_bray_dist, method = "spearman", permutations = 9999)
mantel_result_class

#### ASV Mantel

ASV<-data.table::fread("~/PATH_TO_DATA//ASV_16S_otu_table.csv") # fread because bigger dataset
head(ASV)

head(row.names(ASV))
head(ASV[,1])
head(names(ASV))

ASV <- as.data.frame(ASV)
row.names(ASV) <- ASV[[1]]
ASV[[1]] <- NULL

common_samples <- intersect(rownames(ASV), rownames(df2_t))

# Subset matrices
ASV_filt <- ASV[common_samples, , drop = FALSE]
vir_filt <- df2_t[common_samples, , drop = FALSE]

# Enforce identical order 
ASV_filt <- ASV_filt[order(rownames(ASV_filt)), ]
vir_filt <- vir_filt[order(rownames(vir_filt)), ]

all.equal(row.names(class_filt), row.names(vir_filt))

ASV_bray_dist <- vegdist(ASV_filt, method = "bray")
vir_bray_dist <- vegdist(vir_filt, method = "bray")

mantel_result_ASV <- mantel(ASV_bray_dist, vir_bray_dist, method = "spearman", permutations = 9999)
mantel_result_ASV

# Collect all Mantel values for plot:
mantel_result_ASV
mantel_result 
mantel_result_fam
mantel_result_ord
mantel_result_class
mantel_result_phy

# Check dataframes:

identical(gen, fam)


plot_df<-data.frame(level = c("ASV","Genus", "Family", "Order", "Class", "Phylum"),
                    Mantel_cor = c(0.901, 0.6948, 0.7919, 0.8447, 0.7651, 0.6828),
                    phylo_rank = c(1, 2, 3, 4, 5, 6))


str(mantel_result_ASV)
mantel_result_ASV$statistic
  
plot_df<-data.frame(level = c("ASV","Genus", "Family", "Order", "Class", "Phylum"),
                    Mantel_cor = c(mantel_result_ASV$statistic, mantel_result$statistic, mantel_result_fam$statistic,
                                   mantel_result_ord$statistic, mantel_result_class$statistic, mantel_result_phy$statistic),
                    phylo_rank = c(1, 2, 3, 4, 5, 6)) %>%
  mutate( Mantel_cor = as.numeric(Mantel_cor))

plot_df %>%
  ggplot(., aes(reorder(level, -phylo_rank), Mantel_cor))+
  geom_point()+
  theme_classic()+
  xlab("Phylogenetic Rank")+
  ylab("Mantel Correlation")+
  theme( text = element_text(size = 15))


##### Plot correlation betweeen viral and ASV beta div as a regression
##### Visualising the Mantel test.

head(vir_bray_dist)
head(ASV_bray_dist)

cbind.data.frame(vir_bray_dist, ASV_bray_dist) %>%
  ggplot(., aes(vir_bray_dist, ASV_bray_dist))+
  geom_point( alpha = 0.3)+
  geom_smooth( method = "lm", linetype = "dashed", color = "dodgerblue")+
  xlab("Viral Community Dissimilarity")+
  ylab("Bacterial Community Dissimilarity\n(16S ASV)")+
  theme_classic()+
  theme( text = element_text(size = 15))



