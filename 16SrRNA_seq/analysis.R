library(tidyverse)
library(phyloseq)
library(vegan)
library(ANCOMBC)
library(ggpubr)
library(patchwork)

# run from the repository folder
# setwd("path/to/repository")

dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

meta <- read_tsv("metadata/samples.tsv", show_col_types = FALSE)

theme_pub <- function(legend = "none") {
  theme_classic(base_size = 12, base_family = "sans") +
    theme(axis.line = element_line(linewidth = 0.5, color = "black"),
          axis.ticks = element_line(linewidth = 0.5, color = "black"),
          axis.text = element_text(color = "black", size = 12),
          axis.title = element_text(color = "black", size = 16),
          plot.title = element_text(size = 16, face = "plain", hjust = 0.5),
          legend.position = legend,
          legend.title = element_blank(),
          legend.key.size = unit(0.35, "cm"),
          plot.margin = margin(8, 8, 8, 8))
}

save_pdf <- function(p, file, w, h) ggsave(file.path("figures", file), p, width = w, height = h, units = "in", device = cairo_pdf)
save_png <- function(p, file, w, h) ggsave(file.path("figures", file), p, width = w, height = h, units = "in", dpi = 300)

# remove asvs present in <=2 samples, keep >=5 reads in >=10% of samples, drop lowest 1% IQR
filter_ma <- function(ps, singleton_max = 2, min_count = 5, prevalence = 0.10, var_quantile = 0.01) {
  otu <- as(otu_table(ps), "matrix")
  ps <- prune_taxa(rowSums(otu > 0) > singleton_max, ps)
  otu <- as(otu_table(ps), "matrix")
  ps <- prune_taxa(rowSums(otu >= min_count) >= ceiling(prevalence * nsamples(ps)), ps)
  otu <- as(otu_table(ps), "matrix")
  iqr <- apply(otu, 1, IQR)
  prune_taxa(iqr > quantile(iqr, var_quantile), ps)
}

rarefy <- function(ps) rarefy_even_depth(ps, sample.size = min(sample_sums(ps)), rngseed = 42,
                                         replace = FALSE, trimOTUs = TRUE, verbose = FALSE)

clean_taxa <- function(ps) {
  ps <- subset_taxa(ps, Kingdom == "Bacteria")
  ps <- subset_taxa(ps, is.na(Family) | Family != "Mitochondria")
  ps <- subset_taxa(ps, is.na(Order) | Order != "Chloroplast")
  subset_taxa(ps, !is.na(Phylum) & Phylum != "")
}

run_ancombc <- function(ps) {
  otu <- as(otu_table(ps), "matrix")
  ps <- prune_taxa(rowSums(otu >= 5) >= ceiling(0.10 * nsamples(ps)), ps)
  res <- ancombc2(data = ps, assay_name = "counts", fix_formula = "genotype", group = "genotype",
                  p_adj_method = "BH", prv_cut = 0.10, lib_cut = 0, s0_perc = 0.05, alpha = 0.05,
                  struc_zero = FALSE, neg_lb = FALSE, n_cl = 1, verbose = FALSE)$res
  tx <- data.frame(tax_table(ps), stringsAsFactors = FALSE) %>% rownames_to_column("taxon")
  res %>% select(taxon, lfc = starts_with("lfc_genotype"), q = starts_with("q_genotype")) %>%
    left_join(tx, by = "taxon")
}

# pcoa with marginal boxplots (pc1 on top, pc2 on the right)
pcoa_margins <- function(main, df, cols, p1, p2, xlims, ylims, x_pad, y_pad, alpha_box = 1) {
  x_gap <- diff(range(df$Axis.1)) * 0.35
  x_br <- max(df$Axis.1) + x_gap * 0.35
  x_tick <- x_gap * 0.12
  top <- ggplot(df, aes(x = Axis.1, y = genotype)) +
    geom_boxplot(aes(fill = genotype), width = 0.8, outlier.shape = NA, linewidth = 0.6, alpha = alpha_box) +
    scale_fill_manual(values = cols) +
    scale_x_continuous(limits = c(xlims[1], x_br + x_gap * 1.1)) +
    annotate("segment", x = x_br, xend = x_br, y = 1, yend = 2, linewidth = 0.4) +
    annotate("segment", x = x_br - x_tick, xend = x_br, y = 1, yend = 1, linewidth = 0.4) +
    annotate("segment", x = x_br - x_tick, xend = x_br, y = 2, yend = 2, linewidth = 0.4) +
    annotate("text", x = x_br + x_gap * 0.3, y = 1.5, label = p1, angle = 270,
             hjust = 0.5, vjust = 0.5, size = 3.2, fontface = "italic") +
    theme_void() + theme(legend.position = "none") + coord_cartesian(clip = "off")
  y_br <- max(df$Axis.2) + y_pad * 0.35
  y_tick <- y_pad * 0.12
  right <- ggplot(df, aes(x = genotype, y = Axis.2)) +
    geom_boxplot(aes(fill = genotype), width = 0.8, outlier.shape = NA, linewidth = 0.6, alpha = alpha_box) +
    scale_fill_manual(values = cols) +
    scale_y_continuous(limits = c(ylims[1], y_br + y_pad * 0.9)) +
    annotate("segment", x = 1, xend = 2, y = y_br, yend = y_br, linewidth = 0.4) +
    annotate("segment", x = 1, xend = 1, y = y_br - y_tick, yend = y_br, linewidth = 0.4) +
    annotate("segment", x = 2, xend = 2, y = y_br - y_tick, yend = y_br, linewidth = 0.4) +
    annotate("text", x = 1.5, y = y_br + y_pad * 0.4, label = p2,
             hjust = 0.5, vjust = 0, size = 3.2, fontface = "italic") +
    theme_void() + theme(legend.position = "none") + coord_cartesian(clip = "off")
  top + plot_spacer() + main + right +
    plot_layout(ncol = 2, nrow = 2, widths = c(5, 1), heights = c(1, 5), guides = "collect")
}

no_margins <- function(main) {
  plot_spacer() + plot_spacer() + main + plot_spacer() +
    plot_layout(ncol = 2, nrow = 2, widths = c(5, 1), heights = c(1, 5), guides = "collect")
}

pc_wilcox <- function(df) {
  tibble(axis = c("Axis.1", "Axis.2"),
         p = c(wilcox.test(Axis.1 ~ genotype, data = df, exact = FALSE)$p.value,
               wilcox.test(Axis.2 ~ genotype, data = df, exact = FALSE)$p.value)) %>%
    mutate(p_label = paste0("P = ", formatC(p, digits = 4, format = "f")))
}

p_lab <- function(p) paste0("P = ", formatC(p, digits = 4, format = "f"))


######## PHIL time course (P1 - adult) ########

ages <- c("P1", "P7", "P14", "P21", "Ad")
age_num <- c(P1 = 1, P7 = 7, P14 = 14, P21 = 21, Ad = 28)
cols_tc <- c(WT = "#A7AFB6", PHIL = "#901316")
age_shapes <- c(P1 = 15, P7 = 16, P14 = 17, P21 = 18, Ad = 8)

tc_meta <- meta %>% filter(dataset == "phil_timecourse") %>%
  transmute(SampleID = sample_id, genotype = factor(genotype, levels = c("WT", "PHIL")),
            age = factor(age, levels = ages), seq_run = run)

# the two pacbio runs were denoised separately, asvs are matched by sequence (crosswalk)
cw <- read_csv("data/asv_crosswalk_run1_run2.csv", show_col_types = FALSE)
run1 <- read_csv("data/run1_counts.csv", show_col_types = FALSE) %>% rename(asv_id = 1) %>% mutate(asv_id = as.integer(asv_id))
run1_tax <- read_csv("data/run1_taxonomy.csv", show_col_types = FALSE) %>% rename(asv_id = 1) %>% mutate(asv_id = as.integer(asv_id))
run2 <- read_csv("data/run2_counts.csv", show_col_types = FALSE) %>% rename(asv_id = 1) %>% mutate(asv_id = as.integer(asv_id))
run2_tax <- read_csv("data/run2_taxonomy.csv", show_col_types = FALSE) %>% rename(asv_id = 1) %>% mutate(asv_id = as.integer(asv_id))

c1 <- run1 %>% select(asv_id, all_of(tc_meta$SampleID[tc_meta$seq_run == "pacbio_run1"])) %>%
  mutate(unified_id = paste0("dc89_", asv_id)) %>% select(-asv_id) %>%
  group_by(unified_id) %>% summarise(across(everything(), sum), .groups = "drop")
t1 <- run1_tax %>% mutate(unified_id = paste0("dc89_", asv_id)) %>% select(-asv_id)
c2 <- run2 %>% select(asv_id, all_of(tc_meta$SampleID[tc_meta$seq_run == "pacbio_run2"])) %>%
  left_join(cw %>% select(dc96_asv, unified_id), by = c("asv_id" = "dc96_asv")) %>%
  select(-asv_id) %>% group_by(unified_id) %>% summarise(across(everything(), sum), .groups = "drop")
t2 <- run2_tax %>% left_join(cw %>% select(dc96_asv, unified_id), by = c("asv_id" = "dc96_asv")) %>%
  filter(str_starts(unified_id, "dc96only_")) %>% select(-asv_id)

tc_counts <- full_join(c1, c2, by = "unified_id") %>% mutate(across(-unified_id, ~ replace_na(., 0)))
tc_tax <- bind_rows(t1, t2) %>% distinct(unified_id, .keep_all = TRUE)

otu <- tc_counts %>% column_to_rownames("unified_id") %>% as.matrix()
tax <- tc_tax %>% column_to_rownames("unified_id") %>% as.matrix()
tax <- tax[rownames(otu), , drop = FALSE]

ps_tc <- phyloseq(otu_table(otu, taxa_are_rows = TRUE), tax_table(tax),
                  sample_data(tc_meta %>% column_to_rownames("SampleID"))) %>%
  subset_taxa(Kingdom == "Bacteria") %>%
  subset_taxa(is.na(Family) | Family != "Mitochondria") %>%
  subset_taxa(is.na(Order) | Order != "Chloroplast") %>%
  prune_taxa(taxa_sums(.) >= 5, .)
sample_sums(ps_tc)[sample_sums(ps_tc) < 1000]   # 2 P1 samples, removed
ps_tc <- prune_samples(sample_sums(ps_tc) >= 1000, ps_tc)
ps_tc <- prune_taxa(taxa_sums(ps_tc) > 0, ps_tc)
ps_tc

# alpha diversity
tc_rare <- rarefy(ps_tc)
min(sample_sums(ps_tc))
alpha_tc <- estimate_richness(tc_rare, measures = c("Observed", "Shannon", "Simpson")) %>%
  rownames_to_column("SampleID") %>%
  left_join(tc_meta, by = "SampleID") %>%
  mutate(age_num = age_num[as.character(age)], log_Observed = log10(Observed))

lm_tab <- function(fit, name) {
  s <- summary(fit)$coefficients
  tibble(response = name, term = rownames(s), estimate = s[, 1], p_value = s[, 4], r_squared = summary(fit)$r.squared)
}
tc_lm <- bind_rows(
  lm_tab(lm(log_Observed ~ age_num * genotype, data = alpha_tc), "Observed (log10)"),
  lm_tab(lm(Shannon ~ age_num * genotype, data = alpha_tc), "Shannon"),
  lm_tab(lm(Simpson ~ age_num * genotype, data = alpha_tc), "Simpson"))

per_age <- function(df, y, cutoff) {
  df %>% group_by(age) %>%
    summarise(p = tryCatch(wilcox.test(.data[[y]] ~ genotype, exact = FALSE)$p.value, error = function(e) NA_real_),
              n_WT = sum(genotype == "WT"), n_PHIL = sum(genotype == "PHIL"), .groups = "drop") %>%
    mutate(response = y, sig = ifelse(!is.na(p) & p < cutoff, "*", ""), p_label = p_lab(p))
}
tc_alpha_age <- bind_rows(per_age(alpha_tc, "Observed", 0.1), per_age(alpha_tc, "Shannon", 0.1),
                          per_age(alpha_tc, "Simpson", 0.1))

# beta diversity (same rarefied table)
tc_rel <- transform_sample_counts(tc_rare, function(x) x / sum(x))
bc_tc <- phyloseq::distance(tc_rel, method = "bray")
pcoa_tc <- ordinate(tc_rel, method = "PCoA", distance = bc_tc)
samp_tc <- data.frame(sample_data(tc_rare)) %>% mutate(age_num = age_num[as.character(age)])
perm_tc <- adonis2(bc_tc ~ seq_run + age_num + genotype + age_num:genotype,
                   data = samp_tc, permutations = 999, by = "terms")
perm_tc
perm_tc_age <- map_df(ages, function(a) {
  ps_a <- prune_samples(sample_data(tc_rare)$age == a, tc_rare)
  d_a <- phyloseq::distance(transform_sample_counts(ps_a, function(x) x / sum(x)), method = "bray")
  s_a <- data.frame(sample_data(ps_a))
  res <- adonis2(d_a ~ genotype, data = s_a, permutations = 999)
  tibble(age = a, R2 = res$R2[1], F = res$F[1], p = res$`Pr(>F)`[1],
         n_WT = sum(s_a$genotype == "WT"), n_PHIL = sum(s_a$genotype == "PHIL"))
})
perm_tc_age

# taxa, not rarefied
tc_ra <- transform_sample_counts(ps_tc, function(x) x / sum(x) * 100)
melt_tc <- psmelt(tc_ra)
taxa_tc <- bind_rows(
  melt_tc %>% filter(!is.na(Phylum) & Phylum != "") %>% group_by(Sample, genotype, age, taxon = Phylum) %>%
    summarise(RA = sum(Abundance), .groups = "drop") %>% filter(taxon %in% c("Bacillota", "Bacteroidota")),
  melt_tc %>% filter(!is.na(Class) & Class != "") %>% group_by(Sample, genotype, age, taxon = Class) %>%
    summarise(RA = sum(Abundance), .groups = "drop") %>% filter(taxon == "Gammaproteobacteria"),
  melt_tc %>% filter(Genus == "Ligilactobacillus") %>% group_by(Sample, genotype, age) %>%
    summarise(RA = sum(Abundance), .groups = "drop") %>% mutate(taxon = "Ligilactobacillus")) %>%
  mutate(age_num = age_num[as.character(age)])
tc_taxa <- unique(taxa_tc$taxon)

tc_lm <- bind_rows(tc_lm, map_df(tc_taxa, function(tx) {
  lm_tab(lm(RA ~ age_num * genotype, data = filter(taxa_tc, taxon == tx)), paste0(tx, " (%)"))
}))
tc_taxa_age <- map_df(tc_taxa, function(tx) {
  per_age(filter(taxa_tc, taxon == tx), "RA", 0.05) %>% mutate(response = tx)
})

# F/B ratio
fb_tc <- melt_tc %>% filter(Phylum %in% c("Bacillota", "Bacteroidota")) %>%
  group_by(Sample, genotype, age, Phylum) %>% summarise(RA = sum(Abundance), .groups = "drop") %>%
  pivot_wider(names_from = Phylum, values_from = RA, values_fill = 0) %>%
  mutate(FB = Bacillota / Bacteroidota, age_num = age_num[as.character(age)])
fb_tc %>% filter(!is.finite(FB))   # no Bacteroidota -> ratio not defined
fb_tc <- fb_tc %>% filter(is.finite(FB)) %>% mutate(log_FB = log10(FB))
tc_lm <- bind_rows(tc_lm, lm_tab(lm(log_FB ~ age_num * genotype, data = fb_tc), "F/B ratio (log10)"))
fb_tc_age <- per_age(fb_tc, "FB", 0.1)

# bacterial load (qPCR, P7 - adult)
load_tc <- read_csv("data/bacterial_load_qpcr.csv", show_col_types = FALSE) %>%
  mutate(genotype = factor(genotype, levels = c("WT", "PHIL")),
         age = factor(age, levels = c("P7", "P14", "P21", "Ad")),
         age_num = age_num[as.character(age)], log_load = log10(copies_per_mg))
tc_lm <- bind_rows(tc_lm, lm_tab(lm(log_load ~ age_num * genotype, data = load_tc), "16S copies/mg (log10)"))
load_tc_age <- per_age(load_tc, "copies_per_mg", 0.1)

write_csv(tc_lm, "results/timecourse_linear_models.csv")
write_csv(bind_rows(tc_alpha_age, tc_taxa_age, fb_tc_age, load_tc_age), "results/timecourse_wilcoxon_per_age.csv")
write_csv(as.data.frame(perm_tc) %>% rownames_to_column("term"), "results/timecourse_permanova.csv")
write_csv(perm_tc_age, "results/timecourse_permanova_per_age.csv")

# trajectory plots
traj_plot <- function(df, y, ylab, title, sigs, log_y = FALSE, x_mult = 0.08, pt_alpha = 0.8, right = 16) {
  p <- ggplot(df, aes(x = age_num, y = .data[[y]], color = genotype)) +
    geom_point(size = 0.9, alpha = pt_alpha) +
    geom_smooth(method = "loess", se = TRUE, linewidth = 1, alpha = 0.2) +
    scale_x_continuous(breaks = age_num, labels = names(age_num), expand = expansion(mult = c(x_mult, 0.12)))
  if (log_y) p <- p + scale_y_log10()
  p <- p + scale_color_manual(values = cols_tc) +
    labs(x = NULL, y = ylab, title = title) +
    theme_pub("right") +
    theme(plot.margin = margin(8, right, 8, 8))
  sigs <- sigs %>% filter(sig != "")
  if (nrow(sigs) > 0) {
    if (log_y) {
      rng <- diff(range(log10(df[[y]])))
      ymax <- max(df[[y]])
      sigs$y <- 10^(log10(ymax) + 0.08 * rng)
      top <- 10^(log10(ymax) + 0.18 * rng)
    } else {
      sigs$y <- max(df[[y]]) * 1.05
      top <- max(df[[y]]) * 1.15
    }
    sigs$age_num <- age_num[as.character(sigs$age)]
    p <- p + geom_text(data = sigs, aes(x = age_num, y = y, label = p_label), inherit.aes = FALSE,
                       size = 2.5, vjust = 0, hjust = 0.5, fontface = "italic") +
      coord_cartesian(ylim = c(NA, top), clip = "off")
  }
  p + theme(legend.position = "none")
}

save_pdf(traj_plot(alpha_tc, "Observed", "Observed ASVs (log)", "Observed",
                   filter(tc_alpha_age, response == "Observed"), log_y = TRUE), "tc_alpha_observed_log.pdf", 2.6, 2.6)
save_pdf(traj_plot(alpha_tc, "Shannon", "Shannon diversity", "Shannon",
                   filter(tc_alpha_age, response == "Shannon")), "tc_alpha_shannon.pdf", 2.6, 2.6)
save_pdf(traj_plot(alpha_tc, "Simpson", "Simpson index", "Simpson",
                   filter(tc_alpha_age, response == "Simpson")), "tc_alpha_simpson.pdf", 2.6, 2.6)

for (tx in tc_taxa) {
  p <- traj_plot(filter(taxa_tc, taxon == tx), "RA", "Relative abundance (%)", tx,
                 filter(tc_taxa_age, response == tx), pt_alpha = 0.7, right = 8)
  save_pdf(p, paste0("tc_", tx, ".pdf"), 2.6, 2.6)
}

save_pdf(traj_plot(fb_tc, "FB", "Firmicutes / Bacteroidetes ratio (log scale)", "F/B ratio", fb_tc_age, log_y = TRUE),
         "tc_FB_ratio_log.pdf", 2.6, 2.6)

p_load <- traj_plot(load_tc, "copies_per_mg", "16S rRNA copies/mg (log)", "Bacterial load", load_tc_age,
                    log_y = TRUE, x_mult = 0.1) +
  theme(axis.title = element_text(color = "black", size = 13))
save_pdf(p_load, "tc_bacterial_load.pdf", 2.6, 2.6)

# pcoa trajectory
var_tc <- round(pcoa_tc$values$Relative_eig[1:2] * 100, 1)
pc_tc <- plot_ordination(tc_rel, pcoa_tc, justDF = TRUE) %>% rownames_to_column("SampleID") %>%
  mutate(age_num = age_num[as.character(age)])
cen_tc <- pc_tc %>% group_by(genotype, age, age_num) %>%
  summarise(Axis.1 = mean(Axis.1), Axis.2 = mean(Axis.2), n = n(), .groups = "drop") %>% arrange(genotype, age_num)
x_pad <- diff(range(pc_tc$Axis.1)) * 0.08
y_pad <- diff(range(pc_tc$Axis.2)) * 0.08
xl <- range(pc_tc$Axis.1) + c(-x_pad, x_pad)
yl <- range(pc_tc$Axis.2) + c(-y_pad, y_pad)
main_tc <- ggplot() +
  geom_point(data = pc_tc, aes(x = Axis.1, y = Axis.2, color = genotype, shape = age), size = 1.1, alpha = 0.5) +
  geom_path(data = cen_tc, aes(x = Axis.1, y = Axis.2, color = genotype, group = genotype),
            linewidth = 0.9, arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_point(data = cen_tc, aes(x = Axis.1, y = Axis.2, color = genotype, shape = age), size = 3, stroke = 1) +
  scale_color_manual(values = cols_tc, drop = FALSE) +
  scale_shape_manual(values = age_shapes, drop = FALSE) +
  scale_x_continuous(limits = xl) + scale_y_continuous(limits = yl) +
  labs(x = paste0("PCoA1 (", var_tc[1], "%)"), y = paste0("PCoA2 (", var_tc[2], "%)"), color = "Genotype", shape = "Age") +
  theme_pub("right")
box_tc <- pc_wilcox(pc_tc)
beta_tc <- pcoa_margins(main_tc, pc_tc, cols_tc, box_tc$p_label[1], box_tc$p_label[2], xl, yl, x_pad, y_pad)
save_pdf(beta_tc, "tc_beta_with_boxplots.pdf", 4.2, 3.2)
save_png(beta_tc, "tc_beta_with_boxplots.png", 4.2, 3.2)
save_pdf(main_tc, "tc_beta.pdf", 3.3, 2.7)
save_png(main_tc, "tc_beta.png", 3.3, 2.7)


######## P14 datasets (pacbio run 2) ########

otu2 <- read_csv("data/run2_counts.csv", show_col_types = FALSE) %>% rename_with(~ "asv_id", 1) %>%
  mutate(asv_id = as.character(asv_id)) %>% column_to_rownames("asv_id") %>% as.matrix()
tax2 <- read_csv("data/run2_taxonomy.csv", show_col_types = FALSE) %>% rename_with(~ "asv_id", 1) %>%
  mutate(asv_id = as.character(asv_id), across(where(is.character), ~ na_if(.x, ""))) %>%
  column_to_rownames("asv_id") %>% as.matrix()
meta2 <- meta %>% filter(dataset %in% c("idtr_p14", "mcat_p14")) %>%
  select(SampleID = sample_id, dataset, genotype, age) %>% column_to_rownames("SampleID")
otu2 <- otu2[, intersect(colnames(otu2), rownames(meta2))]
ps_run2 <- clean_taxa(phyloseq(otu_table(otu2, taxa_are_rows = TRUE), tax_table(tax2), sample_data(meta2)))


######## iDTR P14 (cre neg P14 vs cre pos P14) ########

cols_idtr <- c(cre_neg = "#f0b681", cre_pos_idtr = "#a0044d")
labs_idtr <- c(cre_neg = "P14~WT^{Neo}", cre_pos_idtr = "P14~Delta*Eos^{Neo}")

ps_idtr <- subset_samples(ps_run2, dataset == "idtr_p14")
ps_idtr <- prune_taxa(taxa_sums(ps_idtr) > 0, ps_idtr)
idtr_filt <- filter_ma(ps_idtr)

# alpha
idtr_rare <- rarefy(idtr_filt)
min(sample_sums(idtr_filt))
alpha_idtr <- estimate_richness(idtr_rare, measures = c("Observed", "Shannon", "Simpson")) %>%
  rownames_to_column("SampleID") %>%
  left_join(data.frame(sample_data(idtr_rare)) %>% rownames_to_column("SampleID"), by = "SampleID") %>%
  mutate(genotype = factor(genotype, levels = c("cre_neg", "cre_pos_idtr")))

two_group <- function(df, vars, dataset) {
  map_df(vars, function(v) tibble(dataset = dataset, response = v,
                                  n1 = sum(df$genotype == levels(df$genotype)[1]), n2 = sum(df$genotype == levels(df$genotype)[2]),
                                  median1 = median(df[[v]][df$genotype == levels(df$genotype)[1]]),
                                  median2 = median(df[[v]][df$genotype == levels(df$genotype)[2]]),
                                  p_wilcox = wilcox.test(df[[v]] ~ df$genotype, exact = FALSE)$p.value,
                                  p_wilcox_exact = suppressWarnings(wilcox.test(df[[v]] ~ df$genotype)$p.value)))
}
stats_p14 <- two_group(alpha_idtr, c("Observed", "Shannon", "Simpson"), "idtr_p14")

box_bracket <- function(df, y, ylab, title, cols, labs, p = NULL, comp = NULL, lw = 0.5) {
  g <- ggplot(df, aes(x = genotype, y = .data[[y]], fill = genotype)) +
    geom_boxplot(width = 0.55, outlier.shape = NA, linewidth = lw, alpha = 0.9) +
    geom_jitter(width = 0.12, size = 1.8, shape = 21, color = "black", stroke = 0.3) +
    scale_fill_manual(values = cols) +
    scale_x_discrete(labels = labs) +
    labs(x = NULL, y = ylab, title = title) +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.margin = margin(20, 20, 8, 8))
  if (!is.null(comp)) {
    g <- g + stat_compare_means(method = "wilcox.test", label = "p.format", comparisons = list(comp),
                                tip.length = 0.02, size = 3, bracket.size = 0.4)
  } else {
    g <- g + annotate("text", x = 1.5, y = Inf, vjust = -0.6, size = 3, label = format(signif(p, 2)))
  }
  g + coord_cartesian(clip = "off")
}

for (m in c("Observed", "Shannon", "Simpson")) {
  ylab <- c(Observed = "Observed ASVs", Shannon = "Shannon diversity", Simpson = "Simpson index")[m]
  save_pdf(box_bracket(alpha_idtr, m, ylab, m, cols_idtr, parse(text = labs_idtr), comp = c("cre_neg", "cre_pos_idtr"), lw = 0.4),
           paste0("idtr_p14_alpha_", m, ".pdf"), 1.8, 2.8)
}

# beta
idtr_rare <- rarefy(idtr_filt)
idtr_rel <- transform_sample_counts(idtr_rare, function(x) x / sum(x))
bc_idtr <- phyloseq::distance(idtr_rel, method = "bray")
pcoa_idtr <- ordinate(idtr_rel, method = "PCoA", distance = bc_idtr)
perm_idtr <- adonis2(bc_idtr ~ genotype, data = data.frame(sample_data(idtr_rare)), permutations = 999)
perm_idtr

pc_idtr <- plot_ordination(idtr_rel, pcoa_idtr, justDF = TRUE) %>% rownames_to_column("SampleID") %>%
  mutate(genotype = factor(genotype, levels = c("cre_neg", "cre_pos_idtr")))
var_idtr <- round(pcoa_idtr$values$Relative_eig[1:2] * 100, 1)
x_pad <- diff(range(pc_idtr$Axis.1)) * 0.08
y_pad <- diff(range(pc_idtr$Axis.2)) * 0.08
xl <- range(pc_idtr$Axis.1) + c(-x_pad, x_pad)
yl <- range(pc_idtr$Axis.2) + c(-y_pad, y_pad)
main_idtr <- ggplot(pc_idtr, aes(x = Axis.1, y = Axis.2, color = genotype)) +
  geom_point(size = 3, alpha = 0.85) +
  scale_color_manual(values = cols_idtr, labels = parse(text = labs_idtr)) +
  scale_x_continuous(limits = xl, breaks = c(-0.4, 0, 0.4)) + scale_y_continuous(limits = yl) +
  labs(x = paste0("PCoA1 (", var_idtr[1], "%)"), y = paste0("PCoA2 (", var_idtr[2], "%)")) +
  theme_pub("right")
box_idtr <- pc_wilcox(pc_idtr)
beta_idtr <- pcoa_margins(main_idtr, pc_idtr, cols_idtr, box_idtr$p_label[1], box_idtr$p_label[2], xl, yl, x_pad, y_pad)
save_pdf(beta_idtr, "idtr_p14_beta_with_boxplots.pdf", 4.2, 3.2)
save_png(beta_idtr, "idtr_p14_beta_with_boxplots.png", 4.2, 3.2)
save_pdf(no_margins(main_idtr), "idtr_p14_beta.pdf", 4.2, 3.2)
save_png(no_margins(main_idtr), "idtr_p14_beta.png", 4.2, 3.2)

# phyla + F/B, not rarefied
idtr_ra <- transform_sample_counts(ps_idtr, function(x) x / sum(x) * 100)
phy_idtr <- psmelt(idtr_ra) %>% filter(Phylum %in% c("Bacillota", "Bacteroidota")) %>%
  group_by(Sample, genotype, Phylum) %>% summarise(RA = sum(Abundance), .groups = "drop") %>%
  pivot_wider(names_from = Phylum, values_from = RA, values_fill = 0) %>%
  mutate(FB = Bacillota / Bacteroidota, genotype = factor(genotype, levels = c("cre_neg", "cre_pos_idtr")))
stats_p14 <- bind_rows(stats_p14, two_group(phy_idtr, c("Bacillota", "Bacteroidota", "FB"), "idtr_p14"))

for (ph in c("Bacillota", "Bacteroidota")) {
  p <- wilcox.test(phy_idtr[[ph]] ~ phy_idtr$genotype, exact = FALSE)$p.value
  g <- box_bracket(phy_idtr, ph, "Relative abundance (%)", ph, cols_idtr, parse(text = labs_idtr), p = p, lw = 0.4)
  save_pdf(g, paste0("idtr_p14_", ph, ".pdf"), 1.8, 2.8)
  save_png(g, paste0("idtr_p14_", ph, ".png"), 1.8, 2.8)
}

g <- box_bracket(phy_idtr, "FB", "Firmicutes / Bacteroidetes ratio", "iDTR (Exp2)", cols_idtr, parse(text = labs_idtr),
                 comp = c("cre_neg", "cre_pos_idtr"), lw = 0.4)
save_pdf(g, "idtr_p14_FB_ratio.pdf", 1.8, 2.8)
save_png(g, "idtr_p14_FB_ratio.png", 1.8, 2.8)

# ANCOM-BC2, asv level
anc_idtr <- run_ancombc(ps_idtr) %>%
  mutate(label = case_when(!is.na(Species) & Species != "" ~ paste(Genus, Species),
                           !is.na(Genus) & Genus != "" ~ paste0(Genus, " spp."),
                           !is.na(Family) & Family != "" ~ paste0("f_", Family, " spp."),
                           TRUE ~ paste0("ASV_", taxon)))
write_csv(anc_idtr, "results/idtr_p14_ancombc2_asv.csv")
hits_idtr <- anc_idtr %>% filter(q < 0.1) %>% mutate(panel = paste0(label, " (", taxon, ")"))
hits_idtr

asv_idtr <- psmelt(idtr_ra) %>% filter(OTU %in% hits_idtr$taxon) %>%
  left_join(hits_idtr %>% select(taxon, panel, q), by = c("OTU" = "taxon")) %>%
  mutate(genotype = factor(genotype, levels = c("cre_neg", "cre_pos_idtr")))
for (pn in unique(asv_idtr$panel)) {
  d <- filter(asv_idtr, panel == pn)
  g <- ggplot(d, aes(x = genotype, y = Abundance, fill = genotype)) +
    geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3, alpha = 0.9) +
    geom_jitter(width = 0.12, size = 1.4, alpha = 0.7, show.legend = FALSE) +
    annotate("text", x = 1.5, y = Inf, label = formatC(unique(d$q), digits = 3, format = "g"), vjust = -0.6, size = 3) +
    coord_cartesian(clip = "off") +
    scale_fill_manual(values = cols_idtr) +
    scale_x_discrete(labels = parse(text = labs_idtr)) +
    labs(x = NULL, y = "Relative abundance (%)", title = str_wrap(pn, width = 18)) +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(axis.line = element_line(linewidth = 0.4, color = "black"),
          axis.ticks = element_line(linewidth = 0.4, color = "black"),
          axis.text = element_text(color = "black", size = 9),
          axis.title = element_text(color = "black", size = 12),
          plot.title = element_text(size = 10, face = "italic", hjust = 0.5, lineheight = 0.95),
          legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1), plot.margin = margin(20, 10, 16, 6))
  f <- paste0("idtr_p14_ASV_", str_replace_all(str_replace_all(pn, "[^A-Za-z0-9]+", "_"), "^_|_$", ""))
  save_pdf(g, paste0(f, ".pdf"), 1.8, 2.6)
  save_png(g, paste0(f, ".png"), 1.8, 2.6)
}


######## mCat P14 (cre neg vs cre pos, P14) ########

cols_mcat <- c(cre_neg = "#A0A0A4", cre_pos_mcat = "#507DBA")
labs_mcat <- c(cre_neg = "Cre negative", cre_pos_mcat = "Cre positive")

ps_mcat <- subset_samples(ps_run2, dataset == "mcat_p14")
ps_mcat <- prune_taxa(taxa_sums(ps_mcat) > 0, ps_mcat)
mcat_filt <- filter_ma(ps_mcat)

mcat_rare <- rarefy(mcat_filt)
min(sample_sums(mcat_filt))
rich <- estimate_richness(mcat_rare, measures = c("Observed", "Shannon", "Simpson"))
rownames(rich) <- sample_names(mcat_rare)
alpha_mcat <- rich %>% rownames_to_column("SampleID") %>%
  left_join(data.frame(sample_data(mcat_rare)) %>% rownames_to_column("SampleID"), by = "SampleID") %>%
  mutate(genotype = factor(genotype, levels = c("cre_neg", "cre_pos_mcat")))
stats_mcat <- two_group(alpha_mcat, c("Observed", "Shannon", "Simpson"), "mcat_p14")

mcat_panels <- map(c("Observed", "Shannon", "Simpson"), function(m) {
  ylab <- c(Observed = "Observed ASVs", Shannon = "Shannon diversity", Simpson = "Simpson index")[m]
  box_bracket(alpha_mcat, m, ylab, m, cols_mcat, labs_mcat, p = stats_mcat$p_wilcox[stats_mcat$response == m])
})
names(mcat_panels) <- c("Observed", "Shannon", "Simpson")
for (m in names(mcat_panels)) save_pdf(mcat_panels[[m]], paste0("mcat_p14_alpha_", m, ".pdf"), 1.8, 2.8)
for (m in names(mcat_panels)) save_png(mcat_panels[[m]], paste0("mcat_p14_alpha_", m, ".png"), 1.8, 2.8)
mcat_all <- mcat_panels$Observed + mcat_panels$Shannon + mcat_panels$Simpson + plot_layout(nrow = 1)
save_pdf(mcat_all, "mcat_p14_alpha_all.pdf", 7.5, 3)
save_png(mcat_all, "mcat_p14_alpha_all.png", 7.5, 3)

# beta
mcat_rel <- transform_sample_counts(mcat_rare, function(x) x / sum(x))
bc_mcat <- phyloseq::distance(mcat_rel, method = "bray")
pcoa_mcat <- ordinate(mcat_rel, method = "PCoA", distance = bc_mcat)
perm_mcat <- adonis2(bc_mcat ~ genotype, data = data.frame(sample_data(mcat_rare)), permutations = 999)
perm_mcat

pc_mcat <- plot_ordination(mcat_rel, pcoa_mcat, justDF = TRUE) %>% rownames_to_column("SampleID") %>%
  mutate(genotype = factor(genotype, levels = c("cre_neg", "cre_pos_mcat")))
var_mcat <- round(pcoa_mcat$values$Relative_eig[1:2] * 100, 1)
x_pad <- diff(range(pc_mcat$Axis.1)) * 0.08
y_pad <- diff(range(pc_mcat$Axis.2)) * 0.08
xl <- range(pc_mcat$Axis.1) + c(-x_pad, x_pad)
yl <- range(pc_mcat$Axis.2) + c(-y_pad, y_pad)
main_mcat <- ggplot(pc_mcat, aes(x = Axis.1, y = Axis.2, fill = genotype)) +
  geom_point(size = 3, alpha = 0.9, shape = 21, color = "black", stroke = 0.4) +
  scale_fill_manual(values = cols_mcat, labels = labs_mcat) +
  scale_x_continuous(limits = xl) + scale_y_continuous(limits = yl) +
  labs(x = paste0("PCoA1 (", var_mcat[1], "%)"), y = paste0("PCoA2 (", var_mcat[2], "%)")) +
  theme_pub("right")
box_mcat <- pc_wilcox(pc_mcat)
beta_mcat <- pcoa_margins(main_mcat, pc_mcat, cols_mcat, box_mcat$p_label[1], box_mcat$p_label[2], xl, yl, x_pad, y_pad, alpha_box = 0.9)
save_pdf(beta_mcat, "mcat_p14_beta_with_boxplots.pdf", 4.2, 3.2)
save_png(beta_mcat, "mcat_p14_beta_with_boxplots.png", 4.2, 3.2)
save_pdf(no_margins(main_mcat), "mcat_p14_beta.pdf", 4.2, 3.2)
save_png(no_margins(main_mcat), "mcat_p14_beta.png", 4.2, 3.2)

# ANCOM-BC2, genus level
mcat_tax <- data.frame(tax_table(ps_mcat), stringsAsFactors = FALSE)
mcat_genus <- tax_glom(prune_taxa(rownames(mcat_tax)[!is.na(mcat_tax$Genus) & mcat_tax$Genus != ""], ps_mcat),
                       taxrank = "Genus", NArm = TRUE)
anc_mcat <- run_ancombc(mcat_genus)
write_csv(anc_mcat, "results/mcat_p14_ancombc2_genus.csv")
hits_mcat <- anc_mcat %>% filter(q < 0.1) %>% distinct(Genus, q) %>% arrange(q, Genus)
hits_mcat

mcat_ra <- transform_sample_counts(ps_mcat, function(x) x / sum(x) * 100)
mcat_ra_tax <- data.frame(tax_table(mcat_ra), stringsAsFactors = FALSE)
genus_ra <- psmelt(tax_glom(prune_taxa(rownames(mcat_ra_tax)[!is.na(mcat_ra_tax$Genus) & mcat_ra_tax$Genus != ""], mcat_ra),
                            taxrank = "Genus", NArm = TRUE)) %>%
  mutate(genotype = factor(genotype, levels = c("cre_neg", "cre_pos_mcat")))

genus_box <- function(d, ql) {
  ytop <- max(d$Abundance) + 0.12 * diff(range(d$Abundance))
  ggplot(d, aes(x = genotype, y = Abundance, fill = genotype)) +
    geom_boxplot(width = 0.55, outlier.shape = NA, linewidth = 0.5, alpha = 0.9) +
    geom_jitter(width = 0.12, size = 1.8, shape = 21, color = "black", stroke = 0.3, show.legend = FALSE) +
    annotate("text", x = 1.5, y = ytop, label = ql, size = 3) +
    scale_fill_manual(values = cols_mcat, labels = labs_mcat, name = NULL) +
    coord_cartesian(clip = "off")
}

row_panels <- list()
for (i in seq_len(nrow(hits_mcat))) {
  gn <- hits_mcat$Genus[i]
  nm <- ifelse(gn == "ASF356", "Lachnospiraceae (ASF356)", gn)
  ql <- paste0("q=", formatC(hits_mcat$q[i], digits = 3, format = "g"))
  d <- filter(genus_ra, Genus == gn)
  ttl <- str_wrap(nm, width = 14)
  longest <- max(nchar(str_split(ttl, "\n")[[1]]))
  g <- genus_box(d, ql) +
    scale_x_discrete(labels = labs_mcat) +
    labs(x = NULL, y = "Relative abundance (%)", title = ttl) +
    theme_pub() +
    theme(plot.margin = margin(20, 20, 8, 8), axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(size = ifelse(longest > 11, 12, 16), face = "italic", hjust = 0.5))
  f <- paste0("mcat_p14_genus_", str_replace_all(str_replace_all(nm, "[^A-Za-z0-9]+", "_"), "^_|_$", ""))
  save_pdf(g, paste0(f, ".pdf"), 1.7, 2.6)
  save_png(g, paste0(f, ".png"), 1.7, 2.6)
  row_panels[[i]] <- genus_box(d, ql) +
    labs(x = NULL, y = if (i == 1) "Relative abundance (%)" else NULL, title = str_wrap(nm, width = 12)) +
    theme_pub() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.title = element_text(size = 12, face = "italic", hjust = 0.5, lineheight = 0.9),
          axis.title.y = element_text(size = 13),
          plot.margin = margin(20, 6, 8, if (i == 1) 8 else 2),
          legend.position = "right", legend.text = element_text(size = 12), legend.key.size = unit(0.4, "cm"))
}
row_fig <- wrap_plots(row_panels, nrow = 1) + plot_layout(guides = "collect") & theme(legend.position = "right")
row_w <- 1.0 + length(row_panels) * 1.25 + 1.3
save_pdf(row_fig, "mcat_p14_genus_ancombc2_row.pdf", row_w, 2.6)
save_png(row_fig, "mcat_p14_genus_ancombc2_row.png", row_w, 2.6)


######## iDTR adult (illumina, caecal content, 8 weeks) ########

cols_ad <- c(WT = "#f0b681", iDTR = "#a0044d")
labs_ad <- c(WT = "WT^{Neo}", iDTR = "Delta*Eos^{Neo}")

otu3 <- read_csv("data/illumina_counts.csv", show_col_types = FALSE) %>% rename_with(~ "asv_id", 1) %>%
  mutate(asv_id = as.character(asv_id)) %>% column_to_rownames("asv_id") %>% as.matrix()
tax3 <- read_csv("data/illumina_taxonomy.csv", show_col_types = FALSE) %>% rename_with(~ "asv_id", 1) %>%
  mutate(asv_id = paste0("ASV_", asv_id), across(where(is.character), ~ na_if(.x, ""))) %>%
  column_to_rownames("asv_id") %>% as.matrix()
meta3 <- meta %>% filter(dataset == "idtr_adult") %>% select(SampleID = sample_id, dataset, genotype, age) %>%
  column_to_rownames("SampleID")
otu3 <- otu3[, intersect(colnames(otu3), rownames(meta3))]
ps_ad <- clean_taxa(phyloseq(otu_table(otu3, taxa_are_rows = TRUE), tax_table(tax3), sample_data(meta3)))
ps_ad <- prune_taxa(taxa_sums(ps_ad) > 0, ps_ad)
ad_filt <- filter_ma(ps_ad)

# alpha
ad_rare <- rarefy(ad_filt)
min(sample_sums(ad_filt))
rich <- estimate_richness(ad_rare, measures = c("Observed", "Shannon", "Simpson"))
rownames(rich) <- sample_names(ad_rare)   # estimate_richness changes "-" to "."
alpha_ad <- rich %>% rownames_to_column("SampleID") %>%
  left_join(data.frame(sample_data(ad_rare)) %>% rownames_to_column("SampleID"), by = "SampleID") %>%
  mutate(genotype = factor(genotype, levels = c("WT", "iDTR")))
stats_ad <- two_group(alpha_ad, c("Observed", "Shannon", "Simpson"), "idtr_adult")

for (m in c("Observed", "Shannon", "Simpson")) {
  ylab <- c(Observed = "Observed ASVs", Shannon = "Shannon diversity", Simpson = "Simpson index")[m]
  save_pdf(box_bracket(alpha_ad, m, ylab, m, cols_ad, parse(text = labs_ad), comp = c("WT", "iDTR")),
           paste0("idtr_adult_alpha_", m, ".pdf"), 1.8, 2.8)
}

# beta
ad_rare <- rarefy(ad_filt)
ad_rel <- transform_sample_counts(ad_rare, function(x) x / sum(x))
bc_ad <- phyloseq::distance(ad_rel, method = "bray")
pcoa_ad <- ordinate(ad_rel, method = "PCoA", distance = bc_ad)
perm_ad <- adonis2(bc_ad ~ genotype, data = data.frame(sample_data(ad_rare)), permutations = 999)
perm_ad

pc_ad <- plot_ordination(ad_rel, pcoa_ad, justDF = TRUE) %>% rownames_to_column("SampleID") %>%
  mutate(genotype = factor(genotype, levels = c("WT", "iDTR")))
var_ad <- round(pcoa_ad$values$Relative_eig[1:2] * 100, 1)
x_pad <- diff(range(pc_ad$Axis.1)) * 0.08
y_pad <- diff(range(pc_ad$Axis.2)) * 0.08
xl <- range(pc_ad$Axis.1) + c(-x_pad, x_pad)
yl <- range(pc_ad$Axis.2) + c(-y_pad, y_pad)
main_ad <- ggplot(pc_ad, aes(x = Axis.1, y = Axis.2, fill = genotype)) +
  geom_point(size = 3, alpha = 0.9, shape = 21, color = "black", stroke = 0.4) +
  scale_fill_manual(values = cols_ad, labels = parse(text = labs_ad)) +
  scale_x_continuous(limits = xl) + scale_y_continuous(limits = yl) +
  labs(x = paste0("PCoA1 (", var_ad[1], "%)"), y = paste0("PCoA2 (", var_ad[2], "%)")) +
  theme_pub("right")
box_ad <- pc_wilcox(pc_ad)
beta_ad <- pcoa_margins(main_ad, pc_ad, cols_ad, box_ad$p_label[1], box_ad$p_label[2], xl, yl, x_pad, y_pad, alpha_box = 0.9)
save_pdf(beta_ad, "idtr_adult_beta_with_boxplots.pdf", 4.2, 3.2)
save_png(beta_ad, "idtr_adult_beta_with_boxplots.png", 4.2, 3.2)
save_pdf(no_margins(main_ad), "idtr_adult_beta.pdf", 4.2, 3.2)
save_png(no_margins(main_ad), "idtr_adult_beta.png", 4.2, 3.2)

# phyla + F/B, not rarefied
ad_ra <- transform_sample_counts(ps_ad, function(x) x / sum(x) * 100)
phy_ad <- psmelt(ad_ra) %>% group_by(Sample, genotype, Phylum) %>% summarise(RA = sum(Abundance), .groups = "drop") %>%
  pivot_wider(names_from = Phylum, values_from = RA, values_fill = 0) %>%
  mutate(FB = Bacillota / Bacteroidota, genotype = factor(genotype, levels = c("WT", "iDTR")))
phyla_ad <- c("Bacillota", "Bacteroidota", "Pseudomonadota", "Deferribacterota")
stats_ad <- bind_rows(stats_ad, two_group(phy_ad, c(phyla_ad, "FB"), "idtr_adult"))

for (ph in phyla_ad) {
  p <- wilcox.test(phy_ad[[ph]] ~ phy_ad$genotype, exact = FALSE)$p.value
  g <- box_bracket(phy_ad, ph, "Relative abundance (%)", ph, cols_ad, parse(text = labs_ad), p = p)
  save_pdf(g, paste0("idtr_adult_", ph, ".pdf"), 1.8, 2.8)
  save_png(g, paste0("idtr_adult_", ph, ".png"), 1.8, 2.8)
}
g <- box_bracket(phy_ad, "FB", "F/B ratio", "iDTR (exp3)", cols_ad, parse(text = labs_ad), comp = c("WT", "iDTR"))
save_pdf(g, "idtr_adult_FB_ratio.pdf", 1.8, 2.8)
save_png(g, "idtr_adult_FB_ratio.png", 1.8, 2.8)


######## summary tables ########

write_csv(bind_rows(stats_p14, stats_mcat, stats_ad), "results/two_group_wilcoxon.csv")
perm_out <- bind_rows(
  as.data.frame(perm_idtr)[1, ] %>% mutate(dataset = "idtr_p14"),
  as.data.frame(perm_mcat)[1, ] %>% mutate(dataset = "mcat_p14"),
  as.data.frame(perm_ad)[1, ] %>% mutate(dataset = "idtr_adult"))
write_csv(perm_out, "results/permanova_two_group.csv")

sessionInfo()
