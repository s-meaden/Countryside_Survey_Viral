
library(tidyverse)
library(vegan)

# Collect alpha div statistics per sample:
  
df_r<-read.table("PATH_TO_DATA/coverm_relaxed_vOTU_table.tsv",
                  sep = "\t", header = T)
 
df_r2<-df_r %>%
   select( Contig, contains("Read.Count")) %>%
   rename_with(~ sub("_.*", "", .))

rownames(df_r2) <- df_r2[[1]]
df_r2 <- df_r2[ , -1]

df_r2_t <- t(as.matrix(df_r2))

relaxed_shannon <- diversity(df_r2_t, index = "shannon")

relaxed_richness <- rowSums(df_r2_t > 0)

head(relaxed_shannon)
head(relaxed_richness)

### Plot across habitats:

meta<-read.csv("PATH_TO_DATA/env_metadata.csv")

meta<-meta %>%
  select( run_acc_mg, PH2019, LOI2019, BH19, PM_hr, Intensity, Pair)

relaxed_shannon %>%
  reshape2::melt() %>% 
  mutate( run_acc_mg = row.names(.)) %>%
  left_join( ., meta, by = "run_acc_mg") %>%
  group_by( BH19) %>%
  mutate( mean_pH = mean(PH2019)) %>%
  ungroup() %>%
  ggplot(., aes(reorder(BH19, -mean_pH), value))+
  geom_boxplot( aes(fill = mean_pH), alpha = 0.9)+
  # 1. The Aesthetic Litmus Scale
  scale_fill_gradient2(
    low = "#D73027",      
    mid = "#762A83",      
    high = "#2166AC",     
    midpoint = 7,         
    limits = c(0, 14),    
    breaks = seq(0, 14, by = 2), 
    name = "pH"
  )+
  geom_jitter( width = 0.1)+
  theme_classic()+
  theme( text = element_text( size = 15))+
  ylab("Shannon Index")+
  xlab("Broad Habitat Class")

#unique(fq2$run_acc_mg)
unique( meta$run_acc_mg)


relaxed_shannon %>%
  reshape2::melt() %>% 
  mutate(run_acc_mg = row.names(.)) %>%
  left_join(meta, by = "run_acc_mg") %>%  # Note: You don't need the '.' here when piping
  group_by(BH19) %>%
  mutate(mean_pH = mean(PH2019, na.rm = TRUE)) %>%
  ungroup() %>%
  ggplot(aes(x = reorder(BH19, -mean_pH), y = value)) + 
  stat_summary(
    fun = mean, 
    geom = "bar", 
    aes(fill = mean_pH),
    color = "black",     
    alpha = 0.9
  ) +
  
  stat_summary(
    fun.data = mean_se, 
    geom = "errorbar", 
    width = 0.2,
    linewidth = 0.8
  ) +
  
  scale_fill_gradient2(
    low = "#D73027",      
    mid = "#762A83",     
    high = "#2166AC",    
    midpoint = 7,       
    limits = c(0, 14),
    breaks = seq(0, 14, by = 2), 
    name = "pH"
  ) +
  
  geom_jitter(
    width = 0.1, 
    height = 0,       
    alpha = 0.6,  
    size = 2
  ) +
  
  theme_classic() +
  theme(
    text = element_text(size = 15),
    axis.text.x = element_text(angle = 45, hjust = 1) 
  ) +
  ylab("Shannon Index") +
  xlab("Broad Habitat Class") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))

# Repeat for richness:
  
  relaxed_richness %>%
  reshape2::melt() %>% 
  mutate(run_acc_mg = row.names(.)) %>%
  left_join(meta, by = "run_acc_mg") %>%  # Note: You don't need the '.' here when piping
  group_by(BH19) %>%
  mutate(mean_pH = mean(PH2019, na.rm = TRUE)) %>%
  ungroup() %>%
  ggplot(aes(x = reorder(BH19, -mean_pH), y = value)) + 
  stat_summary(
    fun = mean, 
    geom = "bar", 
    aes(fill = mean_pH),
    color = "black",     
    alpha = 0.9
  ) +
  
  stat_summary(
    fun.data = mean_se, 
    geom = "errorbar", 
    width = 0.2,
    linewidth = 0.8
  ) +
  
  scale_fill_gradient2(
    low = "#D73027",      
    mid = "#762A83",     
    high = "#2166AC",    
    midpoint = 7,       
    limits = c(0, 14),
    breaks = seq(0, 14, by = 2), 
    name = "pH"
  ) +
  
  geom_jitter(
    width = 0.1, 
    height = 0,       
    alpha = 0.6,  
    size = 2
  ) +
  
  theme_classic() +
  theme(
    text = element_text(size = 15),
    axis.text.x = element_text(angle = 45, hjust = 1) 
  ) +
  ylab("Richness") +
  xlab("Broad Habitat Class") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))

# And both datasets combined:
  
tmp<-relaxed_richness %>%
  reshape2::melt() %>%
  rename( richness = value) %>%
  mutate( run_acc_mg = row.names(.))

relaxed_shannon %>%
  reshape2::melt() %>%
  rename( shannon = value) %>%
  mutate( run_acc_mg = row.names(.)) %>%
  left_join(tmp, by = "run_acc_mg") %>%
  reshape2::melt(id.vars = "run_acc_mg", variable.name = "metric", value.name = "score") %>%
  left_join(meta, by = "run_acc_mg") %>%
  group_by(BH19) %>%
  mutate(mean_pH = mean(PH2019, na.rm = TRUE)) %>%
  ungroup() %>%

  ggplot(aes(x = reorder(BH19, -mean_pH), y = score)) + 
  
  stat_summary(
    fun = mean, 
    geom = "bar", 
    aes(fill = mean_pH),
    color = "black",
    alpha = 0.9
  ) +
  
  stat_summary(
    fun.data = mean_se, 
    geom = "errorbar", 
    width = 0.2,
    linewidth = 0.8
  ) +
  
  #scale_fill_gradient2(
  #  low = "#D73027", mid = "#762A83", high = "#2166AC", 
  #  midpoint = 7, limits = c(0, 14), breaks = seq(0, 14, by = 2), 
  #  name = "pH"
  #) +
  scale_fill_gradient2(
    low = "#D73027", mid = "#762A83", high = "#2166AC",
    midpoint = 7,
    limits = range(meta$PH2019, na.rm = TRUE),
    breaks = pretty(range(meta$PH2019, na.rm = TRUE), n = 5),
    name = "pH"
  ) +
  geom_jitter(
    width = 0.1, height = 0, alpha = 0.6, size = 2
  ) +
  
  facet_wrap(~ metric, scales = "free_y", ncol = 1) +
  
  theme_classic() +
  theme(
    text = element_text(size = 15),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey90", color = "black"), # Adds a clean header box to the panels
    strip.text = element_text(face = "bold", size = 14)
  ) +
  ylab("Diversity Score") +
  xlab("Broad Habitat Class") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15)))

######## Statistical support for alpha diversity differences:

# Focus on richness.

alpha_div<-tmp %>%
  left_join( meta, by = "run_acc_mg")

hist(alpha_div$richness)

m1<-glm( richness ~ PH2019 + LOI2019 + BH19 + PM_hr, data = alpha_div)
m2<-glm( richness ~ PH2019 + LOI2019 + BH19 + PM_hr, data = alpha_div, family = poisson)

qqnorm(resid(m1))
qqline(resid(m1))
plot(m1)
summary(m1)

deviance(m2) / df.residual(m2)

# Poisson no good (overdispersion)

# Compare Gaussian and negative binomial:

nb_mod<-MASS::glm.nb(richness ~ PH2019 + LOI2019 + BH19 + PM_hr, data = alpha_div)

AIC(m1, nb_mod)

# Negative binomial model has lower AIC.

coefplot::coefplot(nb_mod)

#install.packages('coefplot')

# Model PH as non-linear.
alpha_div %>%
  ggplot(., aes(PH2019, richness))+
  geom_point()+
  geom_smooth( method = "lm", formula = y~poly(x, 3))+
  theme_classic()

# Model LOI as linear.
alpha_div %>%
  ggplot(., aes(LOI2019, richness))+
  geom_point( aes(color = BH19, shape = Intensity))+
  geom_smooth( method = "lm", formula = y~poly(x, 3))+
  #geom_smooth( method = "lm")+
  theme_classic()

# Model all in GAM (excluding intensity):

m_gam <- mgcv::gam(richness ~  s(PH2019) + PM_hr + LOI2019 + BH19, family = mgcv::nb(), data = alpha_div)

AIC(m_gam)
AIC(m1)
AIC(nb_mod)

plot(m_gam)

# Test significance then plot sig factors:

summary(m_gam)

null_ph<-update(m_gam,~.-s(PH2019))

anova(m_gam, null_ph, test = "Chisq") # sig

null_LOI<-update(m_gam,~.-LOI2019)

anova(m_gam, null_LOI, test = "Chisq") # sig

null_BH<-update(m_gam,~.-BH19)

anova(m_gam, null_BH, test = "Chisq") # sig

null_PM<-update(m_gam,~.-PM_hr)

anova(m_gam, null_PM, test = "Chisq") # not sig

##### Random effect model where each pair of sites is random effect:

m_simple <- mgcv::bam(
  richness ~ Intensity + s(Pair, bs="re"),
  family = mgcv::nb(),                        
  data = alpha_div
)

summary(m_simple)

null_intens<-update(m_simple,~.-Intensity)
anova(m_simple, null_intens, test = "Chisq")

#### No effect of land use intensity.


# Assess if result is robust to sequencing effort

fq<-read.table("PATH_TO_DATA/trimmed_fastq_read_counts.tsv",
               header = T)
# Just work with R1 counts as paired end so R2 is identical.

fq<-fq %>%
  mutate( filename = stringi::stri_extract_first_regex(filename, "ERR[0-9]+")) %>%
  mutate( num_reads = num_reads * 2)

alpha_div2<-fq %>%
  rename( run_acc_mg = filename) %>%
  left_join( alpha_div, by = "run_acc_mg")

m_gam2 <- mgcv::gam(richness ~  s(PH2019) + PM_hr + LOI2019 + BH19 + offset(log(num_reads)), family = mgcv::nb(), data = alpha_div2)

summary(m_gam2)

null_ph2<-update(m_gam2,~.-s(PH2019))

anova(m_gam2, null_ph2, test = "Chisq") # sig

null_LOI2<-update(m_gam2,~.-LOI2019)

anova(m_gam2, null_LOI2, test = "Chisq") # sig

null_BH2<-update(m_gam2,~.-BH19)

anova(m_gam2, null_BH2, test = "Chisq") # sig

null_PM2<-update(m_gam2,~.-PM_hr)

anova(m_gam2, null_PM2, test = "Chisq") # not sig

### And same for paired land use intensity:

m_simple2 <- mgcv::bam(
  richness ~ Intensity + s(Pair, bs="re") + num_reads,
  family = mgcv::nb(),                        
  data = alpha_div2
)

summary(m_simple2)

null_intens2<-update(m_simple2,~.-Intensity)
anova(m_simple2, null_intens2, test = "Chisq")





