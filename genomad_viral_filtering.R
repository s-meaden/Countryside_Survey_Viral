
library(tidyverse)

# Select just viral sequences that meet the following criteria:

# as per: https://www.nature.com/articles/s41564-024-01686-x#Sec7

# (2) contigs 
# longer than 10 kb were required to have a geNomad virus score higher than 0.8 
# and to either encode one virus hallmark (for example, terminase, capsid 
# proteins, portal protein and so on), as determined by geNomad, or to have a 
# geNomad virus marker of at least 5.0; (3) contigs shorter than 10 kb and 
# longer than 5 kb were required to have a geNomad virus score higher than 0.9, 
# to encode at least one virus hallmark and to have a virus marker enrichment 
# higher than 2.0. 


# Read in data;

df<-read.delim("~/PATH_TO_DATA/virus_summary.tsv",
               header = T)

stringent_viruses<-df %>%
  mutate(
    retain = case_when(
      length > 10000 & virus_score > 0.8 & n_hallmarks > 0 ~ "yes",
      length <= 10000 & length > 5000 & virus_score > 0.9 & n_hallmarks > 0 & marker_enrichment > 2 ~ "yes",
      TRUE ~ "no"
    )
  ) %>%
  filter( retain == "yes")

# And more relaxed version. 1kb length cutoff and 1+ hallmark
df %>%
  arrange( length) %>%
  head()

df %>%
  arrange( n_hallmarks) %>%
  head()

relaxed_viruses<-df %>%
  mutate(
    retain = case_when( n_hallmarks > 0 ~ "yes",
      TRUE ~ "no")
  ) %>%
  filter( retain == "yes")

# Ok so 1000 is the minimum length.

###### Write outputs.

stringent_vector<-unique(stringent_viruses$seq_name)
write.table(stringent_vector, "~/PATH_TO_DATA/stringent_virus_list.txt",
            row.names = F, quote = F)

system(' open ~/PATH_TO_DATA/stringent_virus_list.txt')

relaxed_vector<-unique(relaxed_viruses$seq_name)
write.table(relaxed_vector, "~/PATH_TO_DATA/relaxed_virus_list.txt",
            row.names = F, quote = F)

system(' open ~/PATH_TO_DATA/relaxed_virus_list.txt')




