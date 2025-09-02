library(metacoder)    # parse_tax_data(), as_phyloseq()
library(phyloseq)     # estimate_richness(), ordinate(), plot_richness()
library(vegan)        # adonis2(), betadisper()
library(readr)        # read_tsv()
library(ape)          # read.tree()
library(ggplot2)      # for any custom plotting you want
library(tidyverse)    # running pipelines 
library(multcompView) # Adding compact letter display (CLD) for post hoc test results
library(performance)  # Checking statistical model assumptions
library(emmeans)      # used after a linear model or ANOVA
library(broom)        # Converts model outputs into tidy data frames
library(RColorBrewer) # Color palettes for plots
library(ggpubr)       # Helps with adding statistical tests to plots, and combines plots
library(multcomp)



##WorkEnvironment
rm(list=ls())
setwd("C:/Users/Gebruiker/Downloads/Heidenskip16S")

# theme for plots 
theme_teije_custom <- function(base_size = 12, base_family = "Georgia") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_text(face = "bold", size = rel(0.9), hjust = 0.5, color = "black"),
      axis.title = element_text(face = "bold", size = rel(0.7), color = "black"),
      axis.text = element_text(size = rel(0.5), color = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      
      
      legend.title = element_text(face = "bold", color = "black", size = rel(0.7)),
      legend.text  = element_text(color = "black", size = rel(0.6)),
      legend.background = element_rect(fill = "white", color = NA),
      legend.box.background = element_rect(fill = "#fdf6e3", color = NA),
      
      # ✅ Make sure major grid lines are ON (these are your y-axis value lines)
      panel.grid.major = element_line(color = "grey80", size = 0.4), 
      panel.grid.minor = element_blank(),
      
      # Keep plot panel white
      panel.background = element_rect(fill = "white", color = NA),
      panel.border = element_rect(color = "black", fill = NA, size = 0.7),
      
      strip.background = element_rect(fill = "#fdf6e3", color = "black"),
      strip.text = element_text(face = "bold", color = "black"),
      
      # Plot background (outside the plot area) beige
      plot.background = element_rect(fill = "#fdf6e3", color = NA)
    )
}


my_palette <- c(
  "#990000",
  "#F4A582",
  "#F34444",
  "#654444",  
  "#D6604D",  
  "#FDDBC7"
)













##IMPORTFILES
#Check the columnnames to merge it correctly

#Load the OTU table and set OTU IDs properly
otu_tbl <- read_tsv("feature-table-filtered16SH.tsv", skip = 1) %>%
  rename(`OTU ID` = `#OTU ID`) %>%
  as.data.frame()

head(colnames(otu_tbl))

tax_tbl <- read_tsv("taxonomy16SH.tsv", comment = "#") %>%
  rename(`OTU ID` = `Feature ID`, taxonomy = `Taxon`) %>%
  as.data.frame()
head(colnames(tax_tbl))
tree <- ape::read.tree("tree16SH.nwk")

#######IMPORT METADATA
metadata <- read_tsv("MetadataH.tsv")
metadata <- metadata %>%
  mutate(Tillage = ifelse(Tillage == "No tilllage", "No tillage", Tillage))
metadata$`Grazing Mangement`[
  metadata$`Grazing Mangement` == "Ungrazed" & metadata$Field == "2, Hs"
] <- "Maize"


metadata <- metadata %>%
  rename(
    SampleID    = SampleID,
    Field       = Field,
    FieldType   = `Field type`,
    MowFreq     = `Mowing Frequency`,
    GrazingMgmt = `Grazing Mangement`,
    CNratio     = `Slurry C/N Ratio, threshold 10 C/N`,
    Tillage     = Tillage
  ) %>%
  mutate(
    SampleID    = as.character(SampleID),
    Field       = factor(Field, levels = paste0(1:6, ", Hs")),
    FieldType   = factor(FieldType, 
                         levels = c("Permanent Grassland",
                                    "Grassland 2023 -> Maizeland 2023/2024")),
    MowFreq     = factor(ifelse(is.na(MowFreq), "no mowing", MowFreq),
                         levels = c("no mowing","1x mown year","2x mown",
                                    "2-3x mown","heavily mown 4-5x")),
    GrazingMgmt = factor(GrazingMgmt, levels = c("Ungrazed","grazed","Maize")),
    CNratio     = as.numeric(CNratio),
    Tillage     = factor(Tillage, levels = c("No tillage", "Cultivated (20 cm)"))
  ) %>%
  mutate(
    Group1 = factor(paste(Field, FieldType, sep = "_")),
    Group2 = factor(paste(MowFreq, GrazingMgmt, CNratio, sep = "_"))
  )


head(colnames(metadata))
colnames(metadata)



######MERGE TAXONOMY AND COUNTS
otu_tax <- otu_tbl %>%
  left_join(tax_tbl, by = "OTU ID") %>%
  dplyr::select(-Confidence)


head(otu_tax$taxonomy)



# First, split taxonomy into separate columns
otu_tax <- otu_tax %>%
  separate(taxonomy,
           into = c("Domain", "Supergroup", "Phylum", "Class", "Order", 
                    "Family", "Genus", "Species"),
           sep = ";",
           fill = "right",  # fill with NA if not all levels present
           remove = FALSE)  # keep original taxonomy string too


# Now parse with OTU IDs as the lowest rank
obj <- parse_tax_data(
  otu_tax,
  class_cols = c("Domain", "Supergroup", "Phylum", "Class", "Order", 
                 "Family", "Genus", "Species")
  
)

obj$data$otu_counts <- obj$data$tax_data %>% dplyr::select(-taxonomy)

ps_obj <- as_phyloseq(obj,
                      otu_table = "otu_counts",
                      otu_id_col = "OTU ID",
                      sample_data = metadata,
                      sample_id_col = "SampleID")

# Manually rename the taxonomy ranks
colnames(tax_table(ps_obj)) <- c("Domain", "Supergroup", "Phylum", "Class", "Order", 
                                 "Family", "Genus", "Species")  # adjust to your actual taxonomy depth


################ALPHADIVERSITY################

#### CALCULATE ALPHA DIVERSITY ###
alpha_div <- estimate_richness(ps_obj) %>%
  rownames_to_column(var = "SampleID") %>%
  rename(Richness = Observed) %>%
  mutate(PielousEvenness = Shannon / log(Richness))

#### MERGE WITH METADATA AND DEFINE FACTORS ###
x <- full_join(alpha_div, metadata, by = "SampleID") %>%
  drop_na(Richness) %>%
  mutate(
    FieldType = fct_relevel(as.factor(FieldType), c("Permanent Grassland", "Grassland 2023 -> Maizeland 2023/2024")),
    Field = fct_relevel(as.factor(Field), paste(1:6, "Hs", sep = ", ")),
    GrazingMgmt = fct_relevel(as.factor(GrazingMgmt), c("Ungrazed", "grazed")),
    MowFreq = fct_relevel(as.factor(MowFreq), c("no mowing", "1x mown year", "2x mown", "2-3x mown", "heavily mown 4-5x")),
    Tillage = fct_relevel(as.factor(Tillage), c("No tillage", "Cultivated (20 cm)")),
    GROUP3 = fct_relevel(as.factor(paste(GrazingMgmt, MowFreq)), 
                         c("grazed 1x mown year", "grazed 2x mown", "grazed 2-3x mown", "Ungrazed heavily mown 4-5x")),
    CNgroup = ifelse(CNratio <= 10, "Low CN", "High CN"),
    GROUP4 = fct_relevel(as.factor(paste(GrazingMgmt, CNgroup)), 
                         c("grazed Low CN", "grazed High CN", "Ungrazed Low CN", "Ungrazed High CN"))
  )

#### LINEAR MODELS + POST-HOC ###
fit_model_with_posthoc <- function(response, predictor, data) {
  model <- lm(as.formula(paste(response, "~", predictor)), data = data)
  print(anova(model))
  emm <- emmeans(model, as.formula(paste("~", predictor)))
  posthoc <- pairs(emm, adjust = "tukey")
  cld_labels <- broom::tidy(cld(emm, Letters = letters)) %>%
    mutate(.group = gsub(" ", "", .group)) %>%
    drop_na()
  list(model = model, cld = cld_labels)
}

models <- list(
  shannon_ft = fit_model_with_posthoc("Shannon", "FieldType", x),
  richness_ft = fit_model_with_posthoc("Richness", "FieldType", x),
  shannon_field = fit_model_with_posthoc("Shannon", "Field", x),
  richness_field = fit_model_with_posthoc("Richness", "Field", x),
  shannon_group3 = fit_model_with_posthoc("Shannon", "GROUP3", x),
  richness_group3 = fit_model_with_posthoc("Richness", "GROUP3", x),
  shannon_group4 = fit_model_with_posthoc("Shannon", "GROUP4", x),
  richness_group4 = fit_model_with_posthoc("Richness", "GROUP4", x),
  shannon_Tillage = fit_model_with_posthoc("Shannon", "Tillage", x),
  richness_Tillage = fit_model_with_posthoc("Richness", "Tillage", x)
)

# Optional advanced model
model_full <- lm(Shannon ~ Field * GrazingMgmt * MowFreq, data = x)
model_opt <- stepAIC(model_full)
performance::check_normality(model_opt)
performance::check_heteroscedasticity(model_opt)
anova(model_opt)

#### PLOTTING FUNCTION ###
plot_alpha <- function(data, response, group_var, cld_data, fill_palette = my_palette, y_max = NULL) {
  ggplot(data, aes_string(x = group_var, y = response, fill = group_var)) +
    geom_boxplot() +
    geom_text(data = cld_data, aes_string(x = group_var, y = y_max, label = ".group"),
              size = 4, vjust = 0.5) +
    scale_fill_manual(values = fill_palette) +
    theme_teije_custom() +
    labs(y = response, x = group_var, fill = "Group") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank())
}

#### PLOTS ###
max_shannon <- max(x$Shannon, na.rm = TRUE) * 1.05
max_richness <- max(x$Richness, na.rm = TRUE) * 1.05

p.rich.group3 <- plot_alpha(x, "Richness", "GROUP3", models$richness_group3$cld, y_max = max_richness)
p.rich.group4 <- plot_alpha(x, "Richness", "GROUP4", models$richness_group4$cld, y_max = max_richness)
p.rich.fieldtype <- plot_alpha(x, "Richness", "FieldType", models$richness_ft$cld, y_max = max_richness)
p.rich.tillage <- plot_alpha(x, "Richness", "Tillage", models$richness_Tillage$cld, y_max = max_richness)
p.rich.field <- plot_alpha(x, "Richness", "Field", models$richness_field$cld, y_max = max_richness)

p.shannon.group3 <- plot_alpha(x, "Shannon", "GROUP3", models$shannon_group3$cld, y_max = max_shannon)
p.shannon.group4 <- plot_alpha(x, "Shannon", "GROUP4", models$shannon_group4$cld, y_max = max_shannon)
p.shannon.fieldtype <- plot_alpha(x, "Shannon", "FieldType", models$shannon_ft$cld, y_max = max_shannon)
p.shannon.tillage <- plot_alpha(x, "Shannon", "Tillage", models$shannon_Tillage$cld, y_max = max_shannon)
p.shannon.field <- plot_alpha(x, "Shannon", "Field", models$shannon_field$cld, y_max = max_shannon)

# Combine and export plots
plot1 <- ggarrange(p.rich.group3, p.shannon.group3, nrow = 1, common.legend = TRUE, legend = "bottom", labels = paste0("(", LETTERS[1:2], ")"))
plot2 <- ggarrange(p.rich.group4, p.shannon.group4, nrow = 1, common.legend = TRUE, legend = "bottom", labels = paste0("(", LETTERS[1:2], ")"))
plot3 <- ggarrange(p.rich.fieldtype, p.shannon.fieldtype, nrow = 1, common.legend = TRUE, legend = "bottom", labels = paste0("(", LETTERS[1:2], ")"))
plot4 <- ggarrange(p.rich.tillage, p.shannon.tillage, nrow = 1, common.legend = TRUE, legend = "bottom", labels = paste0("(", LETTERS[1:2], ")"))
plot5 <- ggarrange(p.rich.field, p.shannon.field, nrow = 1, common.legend = TRUE, legend = "bottom", labels = paste0("(", LETTERS[1:2], ")"))
ggsave("alpha_div_group3.png", plot = plot1, width = 12, height = 6, dpi = 300)
ggsave("alpha_div_group4.png", plot = plot2, width = 12, height = 6, dpi = 300)
ggsave("alpha_div_fieldtype.png", plot = plot3, width = 12, height = 6, dpi = 300)
ggsave("alpha_div_tillage.png", plot = plot4, width = 12, height = 6, dpi = 300)
ggsave("alpha_div_fieldHS.png", plot = plot5, width = 12, height = 6, dpi = 300)
plot1
plot2
plot3
plot4
plot5



#################BETA DIVERSITY##################


# 1. Ordination: NMDS (Bray-Curtis)
nmds <- ordinate(ps_obj, method = "NMDS", distance = "bray")  # Perform NMDS using Bray-Curtis distance


# Fit environmental variables (numeric only, exclude CNratio)
env.data <- as(sample_data(ps_obj), "data.frame") %>%
  dplyr::select(where(is.numeric), -CNratio)

fit <- envfit(
  nmds,
  env.data,
  perm = 999,
  scaling = "sites",
  na.rm = TRUE
)


# Prepare sample metadata with SampleID column
metadata_df <- as(sample_data(ps_obj), "data.frame") %>% rownames_to_column("SampleID")

# Merge NMDS scores with metadata
nmds_scores <- as.data.frame(scores(nmds, display = "sites")) %>%
  rownames_to_column("SampleID") %>%
  left_join(metadata_df, by = "SampleID")

# Prepare arrows for envfit vectors
arrows <- as.data.frame(scores(fit, "vectors")) * ordiArrowMul(fit)
arrows <- as.data.frame(arrows)
arrows$env_var <- rownames(arrows)
colnames(arrows)[1:2] <- c("NMDS1", "NMDS2")

nmds_palette <- c(
  "Permanent Grassland" = "#3CB371",  # green
  "Maize" = "#FFD700",                # yellow
  "Grassland 2023 -> Maizeland 2023/2024" = "#FFD700" # example, adjust as needed
)

# Plot NMDS with environmental fitting vectors
# NMDS plot with environmental vectors
plot_nmds <- ggplot(nmds_scores, aes(x = NMDS1, y = NMDS2)) +
  geom_point(aes(color = FieldType, shape = GrazingMgmt), size = 3, alpha = 0.7) +
  geom_segment(data = arrows, aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.25, "cm")), color = "grey30") +
  geom_text_repel(
    data = arrows,
    aes(x = NMDS1, y = NMDS2, label = env_var),
    size = 3, color = "grey30", max.overlaps = 20
  ) +
  scale_color_manual(values = nmds_palette) +         # Use THIS for color
  labs(title = "Bacteria Heidenskip NMDS with Environmental Fitting",
       color = "Field type", shape = "Grazing Management") +
  theme_teije_custom()
plot_nmds



# 2. PCoA Ordinations (Weighted UniFrac & Bray-Curtis)

# Load rooted phylogenetic tree
phy_tree(ps_obj) <- read.tree("tree16SH.nwk")  

# Merge the rooted tree with the phyloseq object
ps_obj <- merge_phyloseq(ps_obj, phy_tree(ps_obj))

# Weighted UniFrac PCoA
wuni <- ordinate(ps_obj, method = "PCoA", distance = "wunifrac")  # PCoA with Weighted UniFrac
plot_wunifrac <- plot_ordination(ps_obj, wuni, type = "samples", color = "Field", shape = "FieldType") +
  scale_color_manual(values = palette()) +
  theme_teije_custom() +
  labs(title = "Weighted UniFrac PCoA", color = "Field", shape = "FieldType")
plot_wunifrac
# Bray-Curtis PCoA
bray_pcoa <- ordinate(ps_obj, method = "PCoA", distance = "bray")  # PCoA with Bray-Curtis
plot_braypcoa <- plot_ordination(ps_obj, bray_pcoa, type = "samples", color = "Field", shape = "FieldType") +
  scale_color_manual(values = palette()) +
  theme_teije_custom() +
  labs(title = "Bray-Curtis PCoA", color = "Field", shape = "Field Type")
plot_braypcoa



# 3. Beta Dispersion (Assumption Check for PERMANOVA)
#----------------#
# Calculate Bray-Curtis distance matrix
bray_dist <- phyloseq::distance(ps_obj2, method = "bray")

# Check homogeneity of dispersion (betadisper) for each grouping variable
group_vars <- c("FieldType", "GrazingMgmt", "MowFreq", "Field")
for(gv in group_vars) {
  disp <- betadisper(bray_dist, sample_data(ps_obj2)[[gv]])
  cat("\n===== Group Variable:", gv, "=====\n")
  print(anova(disp))
}


#----------------#
# 4. PERMANOVA (adonis2)
#----------------#
# Ensure metadata matches sample_names of ps_obj2
metadata_df2 <- as(sample_data(ps_obj2), "data.frame") %>% rownames_to_column("SampleID")

# Bray-Curtis
permanova_bray <- adonis2(bray_dist ~ FieldType * GrazingMgmt * MowFreq, data = metadata_df2, permutations = 999)
print(permanova_bray)

# Unweighted UniFrac
unifrac_dist <- phyloseq::distance(ps_obj2, method = "unifrac")
permanova_unifrac <- adonis2(unifrac_dist ~ FieldType * GrazingMgmt * MowFreq, data = metadata_df2, permutations = 999)
print(permanova_unifrac)

# Weighted UniFrac
wunifrac_dist <- phyloseq::distance(ps_obj2, method = "wunifrac")
permanova_wunifrac <- adonis2(wunifrac_dist ~ FieldType * GrazingMgmt * MowFreq, data = metadata_df2, permutations = 999)
print(permanova_wunifrac)

adonis2(bray_dist ~ FieldType, data = metadata_df2, permutations = 999)
adonis2(bray_dist ~ GrazingMgmt, data = metadata_df2, permutations = 999)
adonis2(bray_dist ~ MowFreq, data = metadata_df2, permutations = 999)

adonis2(bray_dist ~ FieldType + GrazingMgmt + MowFreq, data = metadata_df2, permutations = 999)

#----------------#
# 5. Save Plots
#----------------#
ggsave("NMDS_Bray_Envfit.png", plot_nmds, width = 8, height = 6, dpi = 300)
ggsave("PCoA_Weighted_UniFrac.png", plot_wunifrac, width = 8, height = 6, dpi = 300)
ggsave("PCoA_Bray_Curtis.png", plot_braypcoa, width = 8, height = 6, dpi = 300)

#----------------#
# EXPLANATION:
#----------------#
# 1. Ordinate NMDS (Bray-Curtis), fit environmental variables, and plot both sites and envfit vectors.
# 2. Run PCoA for both Weighted UniFrac and Bray-Curtis, plot colored by metadata.
# 3. Check beta dispersion (variance in distance to group centroid), a key assumption for PERMANOVA.
# 4. Run PERMANOVA to test for differences in community structure across groups using three distance metrics.
# 5. Save all plots for reporting/publication.






#######TAXONOMIC COMPOSITION
# Agglomerate to phylum level
ps_phylum <- tax_glom(ps_obj, taxrank = "Phylum")

# Transform to relative abundance
ps_rel <- transform_sample_counts(ps_phylum, function(x) x / sum(x))

# Melt for ggplot
df_phylum <- psmelt(ps_rel)

#Changing field type labels
df_phylum$FieldType <- factor(df_phylum$FieldType,
                              levels = c("Permanent Grassland", 
                                         "Grassland 2023 -> Maizeland 2023/2024"),
                              labels = c("P. Grassland", " -> Maizeland'23"))

# Top 10 phyla
top_phyla <- df_phylum %>%
  group_by(Phylum) %>%
  summarise(Abundance = sum(Abundance)) %>%
  top_n(10, Abundance) %>%
  pull(Phylum)

df_phylum$Phylum <- ifelse(df_phylum$Phylum %in% top_phyla, df_phylum$Phylum, "Other")

# Plot
ggplot(df_phylum, aes(x = Sample, y = Abundance, fill = Phylum)) +
  geom_bar(stat = "identity") +
  facet_wrap(~FieldType, scales = "free_x") +
  theme_minimal() +
  labs(title = "Relative Abundance at Phylum Level") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

#######Statistical tests taxonomic composition

# Calculate Bray-Curtis distance matrix
rel_abund_dist <- phyloseq::distance(ps_obj, method = "bray")

# Run PERMANOVA (adonis2)
adonis2(rel_abund_dist ~ Field, data = as(sample_data(ps_rel), "data.frame"))

wilcox.test(Abundance ~ FieldType, data = subset(df_phylum, Phylum == "Firmicutes"))


#########HEATTREE For TAxonomic abundances
#---- TAXONOMIC COMPOSITION ----#

# 1. Agglomerate to phylum level
ps_phylum <- tax_glom(ps_obj, taxrank = "Phylum")

# 2. Transform counts to relative abundance
ps_rel <- transform_sample_counts(ps_phylum, function(x) x / sum(x))

# 3. Melt phyloseq object for ggplot
df_phylum <- psmelt(ps_rel)

# 4. Relabel FieldType factor for plotting clarity
df_phylum$FieldType <- factor(df_phylum$FieldType,
                              levels = c("Permanent Grassland", 
                                         "Grassland 2023 -> Maizeland 2023/2024"),
                              labels = c("P. Grassland", "-> Maizeland'23"))

# 5. Focus on Top 10 phyla (collapse others to "Other")
top_phyla <- df_phylum %>%
  group_by(Phylum) %>%
  summarise(Abundance = sum(Abundance)) %>%
  top_n(10, Abundance) %>%
  pull(Phylum)
df_phylum$Phylum <- ifelse(df_phylum$Phylum %in% top_phyla, df_phylum$Phylum, "Other")

# 6. Plot relative abundance at phylum level
p <- ggplot(df_phylum, aes(x = Sample, y = Abundance, fill = Phylum)) +
  geom_bar(stat = "identity") +
  facet_wrap(~FieldType, scales = "free_x") +
  theme_minimal() +
  labs(title = "Relative Abundance at Phylum Level") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
print(p)

#---- STATISTICAL TESTS ON TAXONOMIC COMPOSITION ----#

# Bray-Curtis distance matrix on relative abundances
rel_abund_dist <- phyloseq::distance(ps_rel, method = "bray")

# PERMANOVA to test community composition differences by Field
adonis_result <- adonis2(rel_abund_dist ~ Field, data = as(sample_data(ps_rel), "data.frame"))
print(adonis_result)

unique(subset(df_phylum, Phylum == "Firmicutes")$Field)

pairwise.wilcox.test(
  subset(df_phylum, Phylum == "Firmicutes")$Abundance,
  subset(df_phylum, Phylum == "Firmicutes")$Field,
  p.adjust.method = "BH" # Adjust for multiple testing
)

table(subset(df_phylum, Phylum == "Firmicutes")$Field)
summary(subset(df_phylum, Phylum == "Firmicutes")$Abundance)
# Wilcoxon rank-sum test for a specific phylum (e.g., Firmicutes) between FieldTypes
firmicutes_test <- wilcox.test(Abundance ~ Field, data = subset(df_phylum, Phylum == "Firmicutes"))
print(firmicutes_test)

#---- HEATTREE FOR TAXONOMIC ABUNDANCES (TEMPLATE) ----#
# Uncomment and complete this section if you wish to visualize with a heat tree
# library(metacoder)
obj_metacoder <- parse_phyloseq(ps_rel)
heat_tree(obj_metacoder,
           node_label = taxon_names,
           node_size = n_obs,
           node_color = some_statistic, # e.g., mean abundance or log2 fold change
           node_color_axis_label = "Relative abundance")

#---- END OF SCRIPT ----#