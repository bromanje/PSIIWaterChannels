#### Trying to fish for taxanomic classification

install.packages(c("rgbif","taxize", "dplyr", "stringr", "tibble"))


library(taxize)
library(dplyr)
library(stringr)
library(tibble)
library(rgbif)
###---Example----####
# ---- INPUT: Vector of species names ----
species_names <- as.vector(psbO_sub_r$os)

# ---- Step 1: Extract unique genera with first representative ----
species_df <- tibble(original_name = species_names) %>%
  mutate(genus = word(original_name, 1)) 

# --- Step 3: Query GBIF for taxonomy info ---
get_gbif_taxonomy <- function(name) {
  gbif_result <- name_backbone(name)
  
  if (!is.null(gbif_result$usageKey)) {
    tibble(
      original_name = name,
      common_name = gbif_result$vernacularName %||% NA,
      family = gbif_result$family %||% NA,
      order = gbif_result$order %||% NA,
      class = gbif_result$class %||% NA,
      phylum = gbif_result$phylum %||% NA,
      kingdom = gbif_result$kingdom %||% NA
    )
  } else {
    message("No match found for: ", name)
    tibble(
      original_name = name,
      common_name = NA,
      family = NA,
      order = NA,
      class = NA,
      phylum = NA,
      kingdom = NA
    )
  }
}

# --- Step 4: Apply to unique genus entries ---
results <- purrr::map_dfr(species_df$original_name, get_gbif_taxonomy)

# --- Step 5: Combine with original dataset ---
final_df <- cbind(psbO_sub_r, results)


####psbo####

# ---- INPUT: Vector of species names ----
species_names.psbo <- as.vector(psbo.rr.newnam$os)
species_seq.psbo <- as.vector(psbo.rr.newnam$tips)

# ---- Step 1: Extract unique genera with first representative ----
species_df.psbo <- tibble(original_name = species_names.psbo) %>%
  mutate(genus = word(original_name, 1),
         seq.name = species_seq.psbo) 

# --- Step 4: Apply to unique genus entries ---
results.psbo <- purrr::map_dfr(species_df.psbo$original_name, get_gbif_taxonomy) ### Needs internet to run! Is API pulling data

# --- Step 5: Combine with original dataset ---
final_df.psbo <- cbind(species_df.psbo, results.psbo)

####psbo####

# ---- INPUT: Vector of species names ----
species_names.psbo.prok <- as.vector(psbo.rr.newnam.prok$os)
species_names.psbo.prok[1] <- "Thermocynechococcus vulcanus"
species_names.psbo.prok[102] <- "Spinacia oleracea"
species_seq.psbo.prok <- as.vector(psbo.rr.newnam.prok$tips)

# ---- Step 1: Extract unique genera with first representative ----
species_df.psbo.prok <- tibble(original_name = species_names.psbo.prok) %>%
  mutate(genus = word(original_name, 1),
         seq.name = species_seq.psbo.prok) 


# --- Step 4: Apply to unique genus entries ---
results.psbo.prok <- purrr::map_dfr(species_df.psbo.prok$original_name, get_gbif_taxonomy) ### Needs internet to run! Is API pulling data ## Seems like it wont run on the either net at CEA...

# --- Step 5: Combine with original dataset ---
final_df.psbo.prok <- cbind(species_df.psbo.prok, results.psbo.prok)


#### psba ####----------------------------------------------------------------
# ---- INPUT: Vector of species names ---
species_names.psba <- as.vector(psba.rr.newnam$tip.label)

# ---- Step 1: Extract unique genera with first representative ---
species_df.psba <- tibble(original_name = species_names.psba) %>%
  mutate(genus = word(original_name, 1)) 

# --- Step 4: Apply to unique genus entries ---
results.psba <- purrr::map_dfr(species_df.psba$original_name, get_gbif_taxonomy)

# --- Step 5: Combine with original dataset ---
final_df.psba <- cbind(species_df.psba, results.psba)

#### psbb ----------------------------------------------------------------
# --- INPUT: Vector of species names ---
species_names.psbb <- as.vector(psbb.rr.newnam$tip.label)

# --- Step 1: Extract unique genera with first representative ---
species_df.psbb <- tibble(original_name = species_names.psbb) %>%
  mutate(genus = word(original_name, 1)) 

# --- Step 4: Apply to unique genus entries ---
results.psbb <- purrr::map_dfr(species_df.psbb$original_name, get_gbif_taxonomy)

# --- Step 5: Combine with original dataset ---
final_df.psbb <- cbind(species_df.psbb, results.psbb)

####psbc####----------------------------------------------------------------
# -- INPUT: Vector of species names ---
species_names.psbc <- as.vector(psbc.rr.newnam$tip.label)

# --- Step 1: Extract unique genera with first representative ---
species_df.psbc <- tibble(original_name = species_names.psbc) %>%
  mutate(genus = word(original_name, 1)) 

# --- Step 4: Apply to unique genus entries ---
results.psbc <- purrr::map_dfr(species_df.psbc$original_name, get_gbif_taxonomy)

# --- Step 5: Combine with original dataset ---
final_df.psbc <- cbind(species_df.psbc, results.psbc)
####psbd####----------------------------------------------------------------
# ---- INPUT: Vector of species names ---
species_names.psbd <- as.vector(psbd.rr.newnam$tip.label)

# ---- Step 1: Extract unique genera with first representative ---
species_df.psbd <- tibble(original_name = species_names.psbd) %>%
  mutate(genus = word(original_name, 1)) 

# --- Step 4: Apply to unique genus entries ---
results.psbd <- purrr::map_dfr(species_df.psbd$original_name, get_gbif_taxonomy)

# --- Step 5: Combine with original dataset ---
final_df.psbd <- cbind(species_df.psbd, results.psbd)


####psbp####----------------------------------------------------------------
# ---- INPUT: Vector of species names
species_names.psbp <- as.vector(psbp.rr.newnam$tip.label)
# ---- Step 1: Extract unique genera with first representative 
species_df.psbp <- tibble(original_name = species_names.psbp) %>%
  mutate(genus = word(original_name, 1)) 
# --- Step 4: Apply to unique genus entries
results.psbp <- purrr::map_dfr(species_df.psbp$original_name, get_gbif_taxonomy)
# --- Step 5: Combine with original dataset
final_df.psbp <- cbind(species_df.psbp, results.psbp)

####psbq####----------------------------------------------------------------
# ---- INPUT: Vector of species names
species_names.psbq <- as.vector(psbq.rr.newnam$tip.label)
# ---- Step 1: Extract unique genera with first representative
species_df.psbq <- tibble(original_name = species_names.psbq) %>%
  mutate(genus = word(original_name, 1)) 
# --- Step 4: Apply to unique genus entries 
results.psbq <- purrr::map_dfr(species_df.psbq$original_name, get_gbif_taxonomy)
# --- Step 5: Combine with original dataset 
final_df.psbq <- cbind(species_df.psbq, results.psbq)


####psbw####----------------------------------------------------------------
# ---- INPUT: Vector of species names 
species_names.psbw <- as.vector(psbw.rr.newnam$tip.label)
# ---- Step 1: Extract unique genera with first representative 
species_df.psbw <- tibble(original_name = species_names.psbw) %>%
  mutate(genus = word(original_name, 1)) 
# --- Step 4: Apply to unique genus entries
results.psbw <- purrr::map_dfr(species_df.psbw$original_name, get_gbif_taxonomy)
# --- Step 5: Combine with original dataset 
final_df.psbw <- cbind(species_df.psbw, results.psbw)


##### turn to csv, edit missing data
 write.csv(final_df.psbo, "Taxonomy/psbo_euk_taxonomy_temp.csv")
 write.csv(final_df.psbo.prok, "Taxonomy/psbo_euk_taxonomy_prok_temp.csv")
 
# write.csv(final_df.psba, "Taxonomy/psba_taxonomy_temp.csv")
# write.csv(final_df.psbb, "Taxonomy/psbb_taxonomy_temp.csv")
# write.csv(final_df.psbc, "Taxonomy/psbc_taxonomy_temp.csv")
# write.csv(final_df.psbd, "Taxonomy/psbd_taxonomy_temp.csv")
# write.csv(final_df.psbp, "Taxonomy/psbp_taxonomy_temp.csv") ### EDIT THESE
# write.csv(final_df.psbq, "Taxonomy/psbq_taxonomy_temp.csv")
# write.csv(final_df.psbw, "Taxonomy/psbw_taxonomy_temp.csv")
