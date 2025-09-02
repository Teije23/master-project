# install.packages(c("readxl","dplyr","readr"))  # run once if needed

library(readxl)  # for reading Excel files
library(dplyr)   # for data manipulation verbs (filter, mutate, etc.)
library(readr)   # for fast reading/writing of CSV and TSV files

# 1) Read in the Excel (skip the descriptive first row)
df <- read_excel(
  "C:/Users/Gebruiker/Downloads/Heidenskip18S/es0c02531_si_002.xlsx",
  sheet = "Sheet1",
  skip  = 1
)

# 1a) Remove any leading "#" from the taxonomic column names
colnames(df) <- gsub("^#", "", colnames(df))

# 2) Collapse the four binary flags into one Functional_Group column
df <- df %>%
  mutate(
    Consumers    = as.integer(Consumers),
    Parasites    = as.integer(Parasites),
    Phototrophs  = as.integer(Phototrophs),
    Undetermined = as.integer(Undetermined),
    Functional_Group = case_when(
      Consumers    == 1 ~ "Consumer",
      Parasites    == 1 ~ "Parasite",
      Phototrophs  == 1 ~ "Phototroph",
      Undetermined == 1 ~ "Undetermined",
      TRUE              ~ "Unknown"
    )
  )

# 3) Define the taxonomic hierarchy (from most specific to broadest)
levels <- c("Genus","Family","Order","Class","Phylum","Supergroup","Domain")

# 4) For each rank, find those taxa where ALL children share the same Functional_Group
mapping_list <- lapply(levels, function(lvl) {
  # 4a) Find unanimous taxa at this rank
  unanimous <- df %>%
    group_by_at(lvl) %>%                                # Group by that level
    summarize(n_distinct = n_distinct(Functional_Group), .groups="drop") %>%
    filter(n_distinct == 1) %>%                         # Only keep those with 1 unique group
    pull(!!sym(lvl))                                    # Pull that taxon name
  
  
  # 4b) Extract their single Functional_Group
  df %>%
    filter((!!sym(lvl)) %in% unanimous) %>%
    select(!!sym(lvl), Functional_Group) %>%
    distinct() %>%
    rename(Taxon = !!sym(lvl)) %>%
    mutate(Taxonomic_Level = lvl)
})

# 5) Combine and sort by Taxonomic_Level (Domain → … → Genus) then Taxon
levels_rev <- c("Domain","Supergroup","Phylum","Class","Order","Family","Genus")

functionalgroup_assignmap <- bind_rows(mapping_list) %>%
  # turn Taxonomic_Level into a factor so arrange() uses our custom order
  mutate(Taxonomic_Level = factor(Taxonomic_Level, levels = levels_rev)) %>%
  arrange(Taxonomic_Level, Taxon)        # first by rank, then alphabetically

# 6) Write out the CSV
write_csv(functionalgroup_assignmap, "C:/Users/Gebruiker/Downloads/functionalgroup_assignmapR.csv")


