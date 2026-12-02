
library(tidyverse)

### Read in 16S species abundance table and metadata

ribo2000.spc<-data.table::fread("PATH_TO_ASV_DATA/ribo2000.spc.csv")

ribo2000.spc <- as.data.frame(ribo2000.spc)
row.names(ribo2000.spc) <- ribo2000.spc[[1]]
ribo2000.spc[[1]] <- NULL

head(rownames(ribo2000.spc))

ribo2000.tax<-read.csv("PATH_TO_ASV_TAXAS/ribo2000.tax.csv", row.names = 1)
head(rownames(ribo2000.tax))
head(names(ribo2000.tax))

env<-read.csv("PATH_TO_METADATA/env.csv")

dim(ribo2000.spc)
dim(ribo2000.tax)
dim(env)

head(env)

# Check sample IDs are the row names:

head(rownames(ribo2000.spc))
head(ribo2000.tax)

# Convert ASV table to long format:

abund_long <- ribo2000.spc %>%
  rownames_to_column(var = "site") %>%
  pivot_longer(
    cols = -site,
    names_to = "ASV",
    values_to = "abundance"
  )

head(abund_long)

# Link with taxa

ribo2000.tax <- ribo2000.tax %>%
  rownames_to_column(var = "ASV")

abund_tax <- abund_long %>%
  left_join(ribo2000.tax, by = "ASV")


head(abund_tax)

### Make into OTU tables:

make_otu_table <- function(data, tax_level) {
  
  data %>%
    mutate(
      taxon = if_else(
        is.na(.data[[tax_level]]) | .data[[tax_level]] == "",
        paste0("unclassified_", tax_level),
        as.character(.data[[tax_level]])
      )
    ) %>%
    group_by(site, taxon) %>%
    summarise(
      abundance = sum(abundance),
      .groups = "drop"
    ) %>%
    pivot_wider(
      names_from = taxon,
      values_from = abundance,
      values_fill = 0
    ) %>%
    arrange(site)
}


tax_levels <- c("Phylum", "Class", "Order", "Family", "Genus")

otu_tables <- set_names(
  map(tax_levels, ~ make_otu_table(abund_tax, .x)),
  tax_levels
)


#### Filter out hust samples from the Countryside Survey
phy<-otu_tables$Phylum

phy2<-phy %>%
  filter( grepl("CS19", site))

# Repeat for other levels:

class<-otu_tables$Class
class2<-class %>%
  filter( grepl("CS19", site))

order<-otu_tables$Order
order2<-order %>%
  filter( grepl("CS19", site))

family<-otu_tables$Family
family2<-family %>%
  filter( grepl("CS19", site))

genus<-otu_tables$Genus
genus2<-genus %>%
  filter( grepl("CS19", site))

######### Make a link file for the sample lables.

# 16S metadata:
head(env)

env2<-env %>%
  select( X16S, pH, organic_matter) %>%
  mutate( idx = paste(pH, organic_matter, sep = "_"))

# Metagenome metadata ... meta
mg_meta<-read.csv("PATH_TO_METADATA/env_metadata.csv")
head(mg_meta)

# Select linking variables (pH and LOI):
link<-mg_meta %>%
  select( PH2019, LOI2019, run_acc_mg) %>%
  mutate( idx = paste(PH2019, LOI2019, sep = "_")) %>%
  left_join( env2, by = "idx") %>%
  filter( complete.cases(.))

# Rename to match metagenome label:
phy2<-phy2 %>%
  left_join(link, by = c("site" = "X16S")) %>%
   mutate( site = run_acc_mg) %>%
   # lop off all the unnecessary bits
   select( -LOI2019, -run_acc_mg, -idx, -pH, -organic_matter, -PH2019)

class2<-class2 %>%
  left_join(link, by = c("site" = "X16S")) %>%
  mutate( site = run_acc_mg) %>%
  # lop off all the unnecessary bits
  select( -LOI2019, -run_acc_mg, -idx, -pH, -organic_matter, -PH2019)

order2<-order2 %>%
  left_join(link, by = c("site" = "X16S")) %>%
  mutate( site = run_acc_mg) %>%
  # lop off all the unnecessary bits
  select( -LOI2019, -run_acc_mg, -idx, -pH, -organic_matter, -PH2019)

family2<-family2 %>%
  left_join(link, by = c("site" = "X16S")) %>%
  mutate( site = run_acc_mg) %>%
  # lop off all the unnecessary bits
  select( -LOI2019, -run_acc_mg, -idx, -pH, -organic_matter, -PH2019)

genus2<-genus2 %>%
  left_join(link, by = c("site" = "X16S")) %>%
  mutate( site = run_acc_mg) %>%
  # lop off all the unnecessary bits
  select( -LOI2019, -run_acc_mg, -idx, -pH, -organic_matter, -PH2019)

# Write these out:

#write.csv(phy2, "PATH_TO_DATA/phylum_16S_otu_table.csv",
#          row.names = F, quote = F)
#write.csv(class2, "PATH_TO_DATA/class_16S_otu_table.csv",
#          row.names = F, quote = F)
#write.csv(order2, "PATH_TO_DATA/order_16S_otu_table.csv",
#          row.names = F, quote = F)
#write.csv(family2, "PATH_TO_DATA/family_16S_otu_table.csv",
#          row.names = F, quote = F)
#write.csv(genus2, "PATH_TO_DATA/genus_16S_otu_table.csv",
#          row.names = F, quote = F)


# Also make an ASV level table:

ASV_2<-abund_long %>%
  pivot_wider( names_from = ASV, values_from = abundance) %>%
  filter( grepl("CS19", site)) %>%
  left_join(link, by = c("site" = "X16S")) %>%
  mutate( site = run_acc_mg) %>%
  # lop off all the unnecessary bits
  select( -LOI2019, -run_acc_mg, -idx, -pH, -organic_matter, -PH2019)

write.csv(ASV_2, "PATH_TO_DATA/ASV_16S_otu_table.csv",
          row.names = F, quote = F)




