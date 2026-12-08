##***************************
## Contributors: Purushoth Puvanendran, Ruhi Sajabi, Ivrandeep Kour
##
##***************************

## OBJECTIVE: This script explores whether lineage-specific mutations accumulated in shared transposable elements (TEs) across diverging Trichinella 
## species are distinct enough to classify a sequence's genome of origin.

## _ Packages used -------
library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())
library(viridis)
# + scale_color/fill_viridis_c/d()
theme_set(theme_light())
library(biostrings)
