
library(tidyverse)
library(mgcv)
library(purrr)

# Look at the prevalence of each phage across data.
# Work only with the medium, high and complete genomes.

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

######## Get IDs of the medium - complete genomes

med<-read.csv("~/PATH_TO_DATA//med_high_comp_viral_genomes_list.csv",
              header = T)
colnames(med)<-c("contig")

med %>%
  head()

df3<-df2 %>%
  mutate( contig = row.names(.)) %>%
  reshape2::melt(., id.vars = "contig") %>%
  rename( sample = variable) %>%
  filter( contig %in% med$contig)

dim(df2)
dim(df3)

### Get metadata

meta<-read.csv("~/PATH_TO_DATA/env_metadata.csv")

meta<-meta %>%
  rename( sample = run_acc_mg)

tmp_full<-df3 %>%
  as.data.frame() %>%
  left_join(meta, by = "sample") %>%
  select( contig, sample, value, PH2019,  LOI2019, BH19, PM_hr, Intensity, sub)

head(tmp_full)

############## For the GAM models, working with the medium and above qual genomes
############## and retain those present in 10% or more samples.

tmp_full %>%
  head()

min_samples <- ceiling(0.10 * n_distinct(tmp_full$sample))
# 10 because have 100 samples. Not really needed...

keep_contigs <- tmp_full %>%
  filter(value > 0) %>%
  count(contig) %>%
  arrange( -n) %>%
  head()
  filter(n >= min_samples) %>%
  pull(contig)

length(keep_contigs) # Only 30 kept. Because vOTU data so sparse...

tmp_filtered <- tmp_full %>%
  filter(contig %in% keep_contigs)


# Bring in read counts to use as an offset
fq<-read.table("~/PATH_TO_DATA/trimmed_fastq_read_counts.tsv",
               header = T)

# Parse sample names:

fq2<-fq %>%
  mutate( sample = stringi::stri_extract_first_regex(filename, "ERR[0-9]+")) %>%
  select( sample, num_reads)

fq2 %>%
  head()

tmp_filt2<-tmp_filtered %>%
  left_join( fq2, by = "sample")

###### Now make the GAMs.

tmp_filt2 <- tmp_filt2 %>%
  mutate(BH19 = as.factor(BH19))

# --- 1. Single-vOTU example ---
one_votu <- tmp_filt2 %>%
  filter(contig == "k137_92736484|provirus_28310_52636")

mod <- gam(
  value ~ s(PH2019, k = 5) + BH19 + offset(log(num_reads)),
  data = one_votu,
  family = nb(),
  method = "REML"
)

# Omnibus p-values for BH19 (overall factor) and s(PH2019) (smooth)
anova(mod)

# Detailed coefficients, effective degrees of freedom (edf), and deviance explained
summary(mod)

# Plot partial effects of pH and land use
plot(mod, pages = 1, all.terms = TRUE, shade = TRUE)

######### Ok, now plot each habitat as a line.
######### More complicated as need to average to median sample seq depth
######### and restrict lines to realised pH range i.e. don't extrapolate.

# Reference sequencing depth so all lines are on the same scale
ref_reads <- 1000000

# 1. Build a prediction grid bounded to each habitat's actual pH range
pred_grid <- one_votu %>%
  group_by(BH19) %>%
  summarise(
    min_pH = min(PH2019, na.rm = TRUE),
    max_pH = max(PH2019, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(PH2019 = list(seq(min_pH, max_pH, length.out = 50))) %>%
  unnest(PH2019) %>%
  mutate(num_reads = ref_reads)

# 2. Predict on the link (log) scale and back-transform to expected counts
preds <- predict(mod, newdata = pred_grid, type = "link", se.fit = TRUE)

pred_grid <- pred_grid %>%
  mutate(
    fit = exp(preds$fit),
    lower = exp(preds$fit - 1.96 * preds$se.fit),
    upper = exp(preds$fit + 1.96 * preds$se.fit)
  )

# 3. Plot fitted curves (with depth-standardized observed points)
ggplot(pred_grid, aes(x = PH2019, y = fit, color = BH19)) +
  geom_line(linewidth = 1.1) +
  # Optional: overlay depth-standardized raw points
  geom_point(
    data = one_votu,
    aes(y = value * (ref_reads / num_reads)),
    alpha = 0.6,
    size = 2
  ) +
  labs(
    x = "Soil pH (PH2019)",
    y = paste0("Predicted read count (per ", round(ref_reads / 1e6, 1), "M reads)"),
    color = "Broad Habitat"
  ) +
  theme_classic()+
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = BH19), alpha = 0.12, color = NA)

######## Now repeat for all the vOTUs:

base_grid <- tmp_filt2 %>%
  distinct(sample, BH19, PH2019) %>%
  group_by(BH19) %>%
  summarise(
    min_pH = min(PH2019, na.rm = TRUE),
    max_pH = max(PH2019, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(PH2019 = list(seq(min_pH, max_pH, length.out = 50))) %>%
  unnest(PH2019) %>%
  mutate(num_reads = ref_reads)

# Full-gradient grid (holding habitat constant) to locate each smooth's true peak pH

full_ph_grid <- tibble(
  PH2019 = seq(min(tmp_filt2$PH2019, na.rm = TRUE),
               max(tmp_filt2$PH2019, na.rm = TRUE),
               length.out = 200),
  BH19 = factor(levels(tmp_filt2$BH19)[1], levels = levels(tmp_filt2$BH19)),
  num_reads = ref_reads
)

# 2. Fit GAMs, predict curves, and extract optimum pH per vOTU
fitted_models <- tmp_filt2 %>%
  group_by(contig) %>%
  nest() %>%
  mutate(
    mod = map(data, ~ gam(
      value ~ s(PH2019, k = 5) + BH19 + offset(log(num_reads)),
      data = .x,
      family = nb(),
      method = "REML"
    )),
    opt_pH = map_dbl(mod, ~ {
      curve <- exp(predict(.x, newdata = full_ph_grid, type = "link"))
      full_ph_grid$PH2019[which.max(curve)]
    }),
    preds = map(mod, ~ base_grid %>%
                  mutate(fit = exp(predict(.x, newdata = base_grid, type = "link"))))
  ) %>%
  arrange(opt_pH)

# 3. Create ordered facet labels sorted from lowest to highest optimum pH
contig_order <- fitted_models %>%
  transmute(
    contig,
    opt_pH,
    facet_label = paste0(sub("\\|.*", "", contig), " (pH ", round(opt_pH, 2), ")")
  ) %>%
  mutate(facet_label = factor(facet_label, levels = facet_label))

all_preds <- fitted_models %>%
  select(contig, preds) %>%
  unnest(preds) %>%
  left_join(contig_order, by = "contig")

raw_points <- tmp_filt2 %>%
  mutate(obs_std = value * (ref_reads / num_reads)) %>%
  left_join(contig_order, by = "contig")

# 4. Plot raw depth-standardized points + fitted GAM curves ordered by optimum pH
ggplot(all_preds, aes(x = PH2019, color = BH19)) +
  geom_point(
    data = raw_points,
    aes(y = obs_std),
    alpha = 0.45,
    size = 1.1
  ) +
  geom_line(aes(y = fit), linewidth = 0.85) +
  facet_wrap(~ facet_label, scales = "free_y", ncol = 5) +
  labs(
    x = "Soil pH (PH2019)",
    y = paste0("Read count (standardized to ", round(ref_reads / 1e6, 1), "M reads)"),
    color = "Broad Habitat"
  ) +
  theme_classic() +
  theme(
    strip.text = element_text(size = 7),
    strip.background = element_blank(),
    legend.position = "bottom"
  )


############ Stats:
gam_stats <- tmp_filt2 %>%
  group_by(contig) %>%
  nest() %>%
  mutate(
    prevalence = map_int(data, ~ sum(.x$value > 0)),
    mod = map(data, ~ gam(
      value ~ s(PH2019, k = 5) + BH19 + offset(log(num_reads)),
      data = .x,
      family = nb(),
      method = "REML"
    )),
    aov = map(mod, anova),
    edf_PH   = map_dbl(aov, ~ .x$s.table["s(PH2019)", "edf"]),
    p_PH     = map_dbl(aov, ~ .x$s.table["s(PH2019)", "p-value"]),
    p_BH19   = map_dbl(aov, ~ .x$pTerms.table["BH19", "p-value"]),
    dev_expl = map_dbl(mod, ~ round(summary(.x)$dev.expl * 100, 1)),
    opt_pH   = map_dbl(mod, ~ {
      curve <- exp(predict(.x, newdata = full_ph_grid, type = "link"))
      round(full_ph_grid$PH2019[which.max(curve)], 2)
    })
  ) %>%
  ungroup() %>%
  mutate(
    padj_PH   = p.adjust(p_PH, method = "BH"),
    padj_BH19 = p.adjust(p_BH19, method = "BH"),
    driver = case_when(
      padj_PH < 0.05 & padj_BH19 < 0.05 ~ "pH + Habitat",
      padj_PH < 0.05                    ~ "pH only",
      padj_BH19 < 0.05                  ~ "Habitat only",
      TRUE                              ~ "Neither"
    )
  ) %>%
  select(contig, prevalence, opt_pH, edf_PH, p_PH, padj_PH, p_BH19, padj_BH19, dev_expl, driver) %>%
  arrange(driver, padj_PH, padj_BH19)

# View full results table and driver breakdown
print(gam_stats, n = 30)
count(gam_stats, driver)



####### And check BH19 alone:
gam_stats %>%
  arrange(p_BH19) %>%
  select(contig, prevalence, opt_pH, p_PH, padj_PH, p_BH19, padj_BH19, dev_expl) %>%
  print(n = 15)

# 2. Check how many vOTUs show a BH19 effect when pH is NOT controlled for
tmp_filt2 %>%
  group_by(contig) %>%
  nest() %>%
  mutate(
    p_BH19_alone = map_dbl(data, ~ {
      m <- gam(value ~ BH19 + offset(log(num_reads)), data = .x, family = nb(), method = "REML")
      anova(m)$pTerms.table["BH19", "p-value"]
    })
  ) %>%
  ungroup() %>%
  summarise(
    raw_sig = sum(p_BH19_alone < 0.05),
    fdr_sig = sum(p.adjust(p_BH19_alone, "BH") < 0.05)
  )

### And check not an artefact of sparsity i.e. only present in 10 or so samples:

tmp_filt2 %>%
  group_by(contig) %>%
  nest() %>%
  mutate(
    p_BH19_re = map_dbl(data, ~ {
      m <- gam(
        value ~ s(PH2019, k = 5) + s(BH19, bs = "re") + offset(log(num_reads)),
        data = .x,
        family = nb(),
        method = "REML"
      )
      summary(m)$s.table["s(BH19)", "p-value"]
    })
  ) %>%
  ungroup() %>%
  summarise(
    raw_sig = sum(p_BH19_re < 0.05),
    fdr_sig = sum(p.adjust(p_BH19_re, "BH") < 0.05)
  )

# Pure fixed-effect LRT for BH19 across all 30 vOTUs
fixed_lrt <- tmp_filt2 %>%
  mutate(BH19 = as.factor(BH19)) %>%
  group_by(contig) %>%
  nest() %>%
  mutate(
    m_full = map(data, ~ gam(
      value ~ s(PH2019, k = 5) + BH19 + offset(log(num_reads)),
      data = .x, family = nb(), method = "ML"
    )),
    m_no_hab = map(data, ~ gam(
      value ~ s(PH2019, k = 5) + offset(log(num_reads)),
      data = .x, family = nb(), method = "ML"
    )),
    p_BH19_lrt = map2_dbl(m_no_hab, m_full, ~ anova(.x, .y, test = "Chisq")$`Pr(>Chi)`[2])
  ) %>%
  ungroup() %>%
  summarise(
    raw_sig = sum(p_BH19_lrt < 0.05, na.rm = TRUE),
    fdr_sig = sum(p.adjust(p_BH19_lrt, method = "BH") < 0.05, na.rm = TRUE)
  )

fixed_lrt


########## GAM final

full_ph_grid <- tibble(
  PH2019 = seq(min(tmp_filt2$PH2019, na.rm = TRUE),
               max(tmp_filt2$PH2019, na.rm = TRUE),
               length.out = 200),
  BH19 = factor(levels(tmp_filt2$BH19)[1], levels = levels(tmp_filt2$BH19)),
  num_reads = ref_reads
)

gam_final <- tmp_filt2 %>%
  group_by(contig) %>%
  nest() %>%
  mutate(
    prevalence = map_int(data, ~ sum(.x$value > 0)),
    # REML fit for unbiased smooth estimation, curves, and s(PH2019) test
    m_reml = map(data, ~ gam(
      value ~ s(PH2019, k = 5) + BH19 + offset(log(num_reads)),
      data = .x, family = nb(), method = "REML"
    )),
    # ML fits for Likelihood Ratio Test of fixed-effect BH19
    m_ml_full = map(data, ~ gam(
      value ~ s(PH2019, k = 5) + BH19 + offset(log(num_reads)),
      data = .x, family = nb(), method = "ML"
    )),
    m_ml_red = map(data, ~ gam(
      value ~ s(PH2019, k = 5) + offset(log(num_reads)),
      data = .x, family = nb(), method = "ML"
    )),
    edf_PH   = map_dbl(m_reml, ~ summary(.x)$s.table["s(PH2019)", "edf"]),
    p_PH     = map_dbl(m_reml, ~ summary(.x)$s.table["s(PH2019)", "p-value"]),
    p_BH19   = map2_dbl(m_ml_red, m_ml_full, ~ anova(.x, .y, test = "Chisq")$`Pr(>Chi)`[2]),
    dev_expl = map_dbl(m_reml, ~ round(summary(.x)$dev.expl * 100, 1)),
    opt_pH   = map_dbl(m_reml, ~ {
      curve <- exp(predict(.x, newdata = full_ph_grid, type = "link"))
      round(full_ph_grid$PH2019[which.max(curve)], 2)
    })
  ) %>%
  ungroup() %>%
  mutate(
    padj_PH   = p.adjust(p_PH, method = "BH"),
    padj_BH19 = p.adjust(p_BH19, method = "BH"),
    driver = case_when(
      padj_PH < 0.05 & padj_BH19 < 0.05 ~ "pH + Habitat",
      padj_PH < 0.05                    ~ "pH only",
      padj_BH19 < 0.05                  ~ "Habitat only",
      TRUE                              ~ "Neither"
    )
  ) %>%
  select(contig, prevalence, opt_pH, edf_PH, p_PH, padj_PH, p_BH19, padj_BH19, dev_expl, driver) %>%
  arrange(driver, desc(prevalence))

# Check the 4-way breakdown and inspect top candidates per group
count(gam_final, driver)
print(gam_final, n = 30)


##### And plot results: full 30 facet and exemplars:

# 1. Prediction grid bounded to each habitat's observed pH range
base_grid <- tmp_filt2 %>%
  distinct(sample, BH19, PH2019) %>%
  group_by(BH19) %>%
  summarise(
    min_pH = min(PH2019, na.rm = TRUE),
    max_pH = max(PH2019, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(PH2019 = list(seq(min_pH, max_pH, length.out = 50))) %>%
  unnest(PH2019) %>%
  mutate(num_reads = ref_reads)

# 2. Generate REML curve predictions and join with gam_final stats
plot_models <- tmp_filt2 %>%
  group_by(contig) %>%
  nest() %>%
  mutate(
    mod = map(data, ~ gam(
      value ~ s(PH2019, k = 5) + BH19 + offset(log(num_reads)),
      data = .x, family = nb(), method = "REML"
    )),
    preds = map(mod, ~ base_grid %>%
                  mutate(fit = exp(predict(.x, newdata = base_grid, type = "link"))))
  ) %>%
  select(contig, preds) %>%
  left_join(gam_final, by = "contig") %>%
  arrange(opt_pH) %>%
  mutate(
    short_id = sub("\\|.*", "", contig),
    facet_label = paste0(
      short_id, " [", driver, "]\n",
      "Opt pH: ", opt_pH    ),
    facet_label = factor(facet_label, levels = facet_label)
  )

all_preds <- plot_models %>%
  select(contig, driver, opt_pH, prevalence, facet_label, preds) %>%
  unnest(preds)

raw_points <- tmp_filt2 %>%
  mutate(obs_std = value * (ref_reads / num_reads)) %>%
  left_join(
    select(plot_models, contig, driver, opt_pH, prevalence, facet_label),
    by = "contig"
  )

# --- FIGURE 1: Full 30-panel SI grid (ordered by optimum pH) ---
p_si <- ggplot(all_preds, aes(x = PH2019, color = BH19)) +
  geom_point(
    data = filter(raw_points, value == 0),
    aes(y = obs_std), shape = 1, alpha = 0.25, size = 0.8
  ) +
  geom_point(
    data = filter(raw_points, value > 0),
    aes(y = obs_std), alpha = 0.7, size = 1.2
  ) +
  geom_line(aes(y = fit), linewidth = 0.8) +
  facet_wrap(~ facet_label, scales = "free_y", ncol = 5) +
  labs(
    x = "Soil pH (PH2019)",
    y = paste0("Read count (per ", round(ref_reads / 1e6, 1), "M reads)"),
    color = "Broad Habitat"
  ) +
  theme_classic() +
  theme(
    strip.text = element_text(size = 6.5, lineheight = 1.1),
    strip.background = element_blank(),
    legend.position = "bottom"
  )+
  scale_color_manual(values = colorRampPalette(unname(palette.colors(9, palette = "Okabe-Ito"))[-1])(length(unique(all_preds$BH19))))

p_si


# Pick 4 clean exemplars evenly spaced from lowest to highest optimum pH
chosen_contigs <- robust_exemplars %>%
  slice(round(seq(1, n(), length.out = min(4, n())))) %>%
  pull(contig)

ggplot(filter(all_preds, contig %in% chosen_contigs), aes(x = PH2019, color = BH19)) +
  geom_point(
    data = filter(raw_points, contig %in% chosen_contigs, value == 0),
    aes(y = obs_std), shape = 1, alpha = 0.3, size = 1.1
  ) +
  geom_point(
    data = filter(raw_points, contig %in% chosen_contigs, value > 0),
    aes(y = obs_std), alpha = 0.75, size = 1.6
  ) +
  geom_line(aes(y = fit), linewidth = 1) +
  facet_wrap(~ facet_label, scales = "free_y", ncol = 2) +
  labs(
    x = "Soil pH (PH2019)",
    y = paste0("Read count (per ", round(ref_reads / 1e6, 1), "M reads)"),
    color = "Broad Habitat"
  ) +
  theme_classic() +
  theme(
    strip.text = element_text(size = 8.5, lineheight = 1.15),
    strip.background = element_blank(),
    legend.position = "bottom"
  )+
  scale_color_manual(values = colorRampPalette(unname(palette.colors(9, palette = "Okabe-Ito"))[-1])(length(unique(all_preds$BH19))))

