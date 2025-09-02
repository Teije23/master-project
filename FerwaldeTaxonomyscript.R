


library(tidyr)
library(dplyr)
library(readr)
library(ggplot2)
library(vegan)

rm(list=ls())
setwd("C:/Users/Gebruiker/Downloads/Ferwalde18S")

# theme for plots 
theme_teije_custom <- function(base_size = 12, base_family = "Georgia") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_text(face = "bold", size = rel(0.9), hjust = 0.3, color = "black"),
      axis.title = element_text(face = "bold", size = rel(0.7), color = "black"),
      axis.text = element_text(size = rel(0.5), color = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      
      legend.background = element_rect(fill = "white", color = NA),
      legend.box.background = element_rect(fill = "#fdf6e3", color = NA),
      legend.title = element_text(face = "bold", color = "black", size = 9),
      legend.text  = element_text(color = "black", size = 8),
      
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
  "Consumer"   = "#990000",  # Dark red
  "Parasite"   = "#F33311",  # Medium red
  "Phototroph" = "#FF6666",  # Light red
  "Unknown"    = "#FFB3B3"   # Pale red-pink
)


##Part 1: Classify ASVs into functional groups

#Load your taxonomy table
taxonomy <- read_tsv("taxonomyF.tsv")

#Split the 'Taxon' string into separate columns
taxonomy_split <- taxonomy %>%
  separate(Taxon,
           into = c("Domain","Supergroup","Phylum","Class","Order","Family","Genus"),
           sep = ";", fill = "right", extra = "drop")

# Load your functional-group mapping
reference <- read_csv("functionalgroup_assignmap.csv")

# # Create a function that checks each taxonomic level (from specific to broad)
# and assigns the ASV of the most specific taxonomic rank to the first matching functional group
assign_group <- function(row, ref) {
  # Order of ranks: start specific and go broad
  levels <- c("Genus","Family","Order","Class","Phylum","Supergroup","Domain")
  for (lvl in levels) {
    # Extract the value in this taxonomic column
    val <- as.character(row[[lvl]])
    # See if there is a matching row in the reference table
    match <- ref %>%
      filter(Taxonomic_Level == lvl, Taxon == val)
    # If found, grab its Functional_Group and return it
    if (nrow(match) > 0) {
      return(match$Functional_Group[1])
    }
  }
  # If no match at any level, label as "Unknown"
  return("Unknown")
}

# Apply it to taxonomy_split (not to taxonomy)
taxonomy_split$Functional_Group <- apply(taxonomy_split, 1, assign_group, ref = reference)

# If you want to keep Feature ID and Confidence, just bind them back
result <- taxonomy_split %>%
  as_tibble() %>%
  dplyr::select(`Feature ID`, Confidence, Domain:Genus, Functional_Group) %>%
  dplyr::rename(FeatureID = `Feature ID`)


## Make sure only expected functional groups are kept; everything else = "Unknown"
result <- result %>%
  mutate(Functional_Group = ifelse(
    Functional_Group %in% c("Consumer", "Parasite", "Phototroph"),
    Functional_Group,
    "Unknown"
  ))

# Save your final annotated table
write_tsv(result, "taxonomy_with_functional_groupsF.tsv")

# Check
table(result$Functional_Group)






##Part 2: Join feature table and summarize abundances

# Load feature table that contains the ASV counts (QIIME2 exported TSV, skip 1st line if it's a comment)
feature_table <- read_tsv("feature-table-filtered-protistsF.tsv", skip = 1) %>%
  rename(FeatureID = `#OTU ID`)

# Load functional group assignments
functional_groups <- read_tsv("taxonomy_with_functional_groupsF.tsv") 
colnames(functional_groups)
# Join ASV counts with functional group, so then you have 4 columns: FeatureID,SampleID,Abundance,Functional_Group
long_counts <- feature_table %>%
  pivot_longer(cols = -FeatureID, names_to = "SampleID", values_to = "Abundance") %>% ## turns it into a FeatureID,SampleID,Abundance format
  left_join(functional_groups, by = "FeatureID") %>% ##adds functional group
  filter(!is.na(Functional_Group), Abundance > 0) ##keeps only row where there is a functional group, so abundance > 0






##Part 3: Add metadata and summarize per field

##Load metadata and keep only sample + field info
metadata <- read_tsv("MetadataF.tsv")

metadata <- metadata %>%
  mutate(FieldTypeShort = case_when(
    `Field type` == "Permanent Grassland" ~ "P. Grass",
    `Field type` == "Maizeland 5th year" ~ "Maize 5th",
    `Field type` == "Maizeland 3rd year" ~ "Maize 3rd",
    `Field type` == "Old herb-rich Grassland" ~ "Old Grass",
    `Field type` == "Maizeland 2022 -> Grassland 2023" ~ "Trans.Grass",
    TRUE ~ as.character(`Field type`)
  ))

# Merge with long count table
long_counts <- left_join(long_counts, metadata, by = "SampleID")

summary_data <- long_counts %>%
  group_by(Field, Functional_Group) %>% 
  summarise(Total_Abundance = sum(Abundance), .groups = "drop") ##For each combination, it adds up all the ASV read counts (abundances). 

summary_rel <- summary_data %>%
  group_by(Field) %>%
  mutate(Relative_Abundance = Total_Abundance / sum(Total_Abundance)) %>%
  ungroup()
##The result is a summary table with how many total reads were assigned to each functional group in each field.
summary_rel <- summary_rel %>%
  left_join(metadata %>% dplyr::select(Field, FieldTypeShort) %>% distinct(), by = "Field") %>%
  mutate(FieldLabel = paste(Field, FieldTypeShort, sep = " "))


##Part 4: Plot absolute and relative abundance

plot_total <- ggplot(summary_data, aes(x = Field, y = Total_Abundance, fill = Functional_Group)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(title = "Functional Group Composition per Field",
       x = "Field", y = "Total Abundance", fill = "Functional Group") +
  scale_fill_manual(values = my_palette) + 
  theme_teije_custom()
plot_total

plot_relative <- ggplot(summary_rel, aes(x = FieldLabel, y = Relative_Abundance, fill = Functional_Group)) +
  geom_bar(stat = "identity", position = "fill") +
  labs(title = "Relative Functional Group Composition per Field, Ferwalde",
       x = "Field", y = "Proportion", fill = "Functional Group") +
  scale_fill_manual(values = my_palette) +
  theme_teije_custom() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
plot_relative


#plot_relative <- ggplot(summary_rel, aes(x = Field, y = Relative_Abundance, fill = Functional_Group)) +
#  geom_bar(stat = "identity", position = "fill") +
#  labs(title = "Relative Functional Group Composition per Field",
#       x = "Field", y = "Proportion", fill = "Functional Group") +
#  scale_fill_manual(values = my_palette) + 
#  theme_teije_custom()
#plot_relative

table(long_counts$Functional_Group)

ggsave("absolute_abundanceFW.png", plot_total, width=8, height=5, dpi=300)
ggsave("relative_abundance_functionalgroups_FW.png",  plot_relative, width=8, height=5, dpi=300)

###### STATISTICAL TEST: PERMANOVA ######

#Create wide-format table (samples × functional groups)
wide_abundance <- long_counts %>%
  group_by(SampleID, Field, Functional_Group) %>%
  summarise(Total = sum(Abundance), .groups = "drop") %>%
  pivot_wider(
    names_from = Functional_Group,
    values_from = Total,
    values_fill = list(Total = 0)  # Replace missing values with 0
  )

#Clean data — ensure 'Field' is a factor and no NAs remain
wide_abundance <- wide_abundance %>%
  filter(!is.na(Field)) %>%
  mutate(
    Field = as.factor(Field),
    across(where(is.numeric), ~ replace_na(., 0))
  )

#Define abundance matrix and grouping variable
abund_matrix <- wide_abundance %>%
  select(-SampleID, -Field)

group_factor <- wide_abundance$Field  # This is your grouping variable

#Run PERMANOVA using Bray-Curtis dissimilarity
adonis_result <- adonis2(
  abund_matrix ~ group_factor,
  method = "bray",
  permutations = 999
)

#Display PERMANOVA results
print(adonis_result)

#Load necessary packages
library(vegan)
library(ggplot2)

#Prepare abundance matrix (numeric columns only)
abund_matrix <- wide_abundance %>%
  select(Consumer, Parasite, Phototroph, Unknown)  # Adjust if you have more groups

#Run NMDS using Bray-Curtis distance
set.seed(123)  # For reproducibility
nmds <- metaMDS(abund_matrix, distance = "bray", k = 2, trymax = 100)

#Extract NMDS coordinates and add Field info
nmds_points <- as.data.frame(nmds$points)
nmds_points$Field <- wide_abundance$Field  # Grouping variable

#Plot NMDS results
ggplot(nmds_points, aes(x = MDS1, y = MDS2, color = Field)) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(
    title = "NMDS of Functional Group Composition by Field",
    x = "NMDS1",
    y = "NMDS2",
    color = "Field"
  )


#
