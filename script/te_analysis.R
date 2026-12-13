##***************************
## Contributors: Purushoth Puvanendran, Ruhi Sajabi, Ivrandeep Kour, Jordyn Anene, Minh-Phuc Pham
##
##***************************

## OBJECTIVE: This script explores whether lineage-specific mutations accumulated in shared transposable elements (TEs) across diverging Trichinella 
## species are distinct enough to classify a sequence's genome of origin.

## Clear the Console ------- 
rm(list = ls())

## Packages used ------- 
library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())
library(viridis)
theme_set(theme_light())
library(stats)
library(Biostrings)
library(randomForest)
library(muscle)
#install.packages("HiddenMarkov")
#install.packages("HMM")
library(HiddenMarkov)
library(HMM)

## 1. Assign CSV Filenames to Variables -------
df_spiralis <- read_csv("../data/GCA_001447595.1.csv") # Trichinella spiralis
df_nativa <- read_csv("../data/GCA_001447565.2.csv") # Trichinella nativa 
df_britovi <- read_csv("../data/GCA_001447585.1.csv") # Trichinella britovi 
df_pseudospiralis <- read_csv("../data/GCA_001447575.1.csv") # Trichinella pseudospiralis 
df_murrelli <- read_csv("../data/GCA_001447425.1.csv") # Trichinella murrelli 
df_nelsoni <- read_csv("../data/GCA_001447455.1.csv") # Trichinella nelsoni 
df_spT8 <- read_csv("../data/GCA_001447745.1.csv") # Trichinella sp. T8 
df_spT9 <- read_csv("../data/GCA_001447505.1.csv") # Trichinella sp. T9 
df_papuae <- read_csv("../data/GCA_001447755.1.csv") # Trichinella papuae 
df_zimbabwensis <- read_csv("../data/GCA_001447665.1.csv") # Trichinella zimbabwensis 
df_patagoniensis <- read_csv("../data/GCA_001447655.1.csv") # Trichinella patagoniensis 
df_spT6 <- read_csv("../data/GCA_001447435.1.csv") # Trichinella sp. T6 (T6)

## 2. Loop Through Vectors -------

## _Species ------
df_list <- list(df_spiralis, df_nativa, df_britovi, df_pseudospiralis, df_murrelli, df_nelsoni, df_spT8, df_spT9,df_papuae, df_zimbabwensis, df_patagoniensis, df_spT6)

taxon_names <- c( "spiralis", "nativa", "britovi", "pseudospiralis", "murrelli", "nelsoni", "spT8", "spT9", "papuae", "zimbabwensis", "patagoniensis", "spT6" )

## _TE classes ------
ls_non_te = c("simple_repeat", "Simple_repeat","Low_complexity", "Satellite", "rRNA", "snRNA", "ARTEFACT", "Unknown")

ls_dna_transposon = c("DNA/hAT","DNA/hAT-Ac","DNA/MULE-MuDR","DNA/PIF-Harbinger","DNA/TcMar-ISRm11","DNA/TcMar-Mariner","DNA/TcMar-Pogo","DNA/TcMar-Tc1","DNA/TcMar-Tc4")

ls_retrotransposon = c("LINE/CR1","LINE/RTE-BovB","LTR/Gypsy","LTR/Ngaro","LTR/Pao","PLE","PLE/Naiad","SINE/tRNA-Deu-L2","SINE/tRNA-RTE")


## 3. Filtering out non-transposable elements from files ------
for (i in 1:length(df_list)) { 
  df_list[[i]] <- df_list[[i]] |> 
    filter(matching_class %notin% ls_non_te) 
}

## 4. Exploratory k-mer Analysis Calibrated to Shortest Sequence ------
missing.data <- 0.01

# Find the shortest cleaned sequence length across all species in `df_list`
k <- min(sapply(df_list, function(df) {
  seqs <- str_remove_all(df$nucl_seq[!is.na(df$nucl_seq)], "^N+|^N+$|-")
  seqs <- seqs[str_count(seqs, "N") <= (missing.data * str_count(df$nucl_seq[!is.na(df$nucl_seq)])) & str_length(seqs) > 0]
  min(str_length(seqs))
}))

df_kmer_all <- tibble()

for (i in 1:length(df_list)) {
  # Clean sequences and tag with taxon name + broad TE category (DNA vs. Retrotransposon)
  df_curr <- df_list[[i]] |>
    filter(!is.na(nucl_seq)) |>
    mutate(
      taxon = taxon_names[i],
      te_type = case_when(
        matching_class %in% ls_dna_transposon  ~ "DNA Transposon",
        matching_class %in% ls_retrotransposon ~ "Retrotransposon",
        TRUE                                   ~ "Other"
      ),
      nucl_seq2 = str_remove_all(nucl_seq, "^N+|^N+$|-")
    ) |>
    filter(
      str_count(nucl_seq2, "N") <= (missing.data * str_count(nucl_seq)),
      str_length(nucl_seq2) >= k
    )
  
  # Compute k-mer frequencies calibrated to the shortest sequence length (k)
  dna_seqs  <- DNAStringSet(df_curr$nucl_seq2)
  kmer_freq <- as.data.frame(oligonucleotideFrequency(dna_seqs, width = k, as.prob = TRUE))
  
  # Combine metadata + k-mer features for this species
  df_curr_kmer <- bind_cols(
    df_curr |> select(taxon, repeat_id, matching_class, te_type, perc_div),
    kmer_freq
  )
  
  df_kmer_all <- bind_rows(df_kmer_all, df_curr_kmer)
}

## _ Summary Table 1: Mean k-mer profile & divergence per species ------
tbl_kmer_by_species <- df_kmer_all |>
  group_by(taxon) |>
  summarize(
    n_sequences = n(),
    mean_div    = round(mean(perc_div, na.rm = TRUE), 2),
    across(where(is.numeric) & !c(n_sequences, mean_div, perc_div), \(x) round(mean(x, na.rm = TRUE), 5))
  )

## _ Summary Table 2: Top k-mers abundant within species yet variable across species ------
# Combine high overall abundance (mean_freq) with strong between-species spread (sd_across_species)
tbl_top_variable_kmers <- tbl_kmer_by_species |>
  select(-n_sequences, -mean_div) |>
  pivot_longer(cols = -taxon, names_to = "kmer", values_to = "mean_freq") |>
  group_by(kmer) |>
  summarize(
    overall_mean      = round(mean(mean_freq), 5),
    max_species_mean  = round(max(mean_freq), 5),
    top_taxon         = taxon[which.max(mean_freq)],
    sd_across_species = round(sd(mean_freq), 5),
    # Score rewards motifs that are both abundant in at least one species AND variable across taxa
    discrim_score     = round(max_species_mean * sd_across_species, 8)
  ) |>
  arrange(desc(discrim_score))

print(head(tbl_top_variable_kmers, 15))

## _ Exploratory Plot: Top 6 most abundant & variable k-mers across species ------
top_6_kmers <- tbl_top_variable_kmers$kmer[1:6]

p_kmer_explore <- df_kmer_all |>
  select(taxon, te_type, all_of(top_6_kmers)) |>
  pivot_longer(cols = all_of(top_6_kmers), names_to = "kmer", values_to = "freq") |>
  ggplot(aes(x = taxon, y = freq, fill = taxon)) +
  geom_boxplot(outlier.size = 0.4) +
  facet_wrap(~ kmer, scales = "free_y") +
  scale_fill_viridis_d() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = paste0("Top 6 Abundant & Species-Variable TE ", k, "-mer Motifs"),
    x = "Species (Taxon)",
    y = paste0(k, "-mer Frequency"),
    fill = "Taxon"
  )

p_kmer_explore
ggsave("../output/p_kmer_explore.png", plot = p_kmer_explore, width = 12, height = 8)

## _ Exploratory Plot 2: Top 6 most abundant & variable 4-mers across species ------
#creating a seperate 4-mer object to not overwrite the 6-mers
k_4 <- 4
df_kmer_all_4 <- tibble()

for (i in 1:length(df_list)) {
  
  # Cleaning and adding taxon/TE category below
  df_curr <- df_list[[i]] |>
    filter(!is.na(nucl_seq)) |>
    mutate(
      taxon = taxon_names[i],
      te_type = case_when(
        matching_class %in% ls_dna_transposon  ~ "DNA Transposon",
        matching_class %in% ls_retrotransposon ~ "Retrotransposon",
        TRUE                                   ~ "Other"
      ),
      nucl_seq2 = str_remove_all(nucl_seq, "^N+|^N+$|-")
    ) |>
    filter(
      str_count(nucl_seq2, "N") <=
        (missing.data * str_count(nucl_seq)),
      str_length(nucl_seq2) >= k_4
    )
 # Calculating 4-mer frequencies below
  dna_seqs_4 <- DNAStringSet(df_curr$nucl_seq2)
  
  kmer_freq_4 <- as.data.frame(
    oligonucleotideFrequency(
      dna_seqs_4,
      width = k_4,
      as.prob = TRUE
    )
  )
  # Combining sequence information and the 4-mer feature's below
  df_curr_kmer_4 <- bind_cols(
    df_curr |>
      select(taxon, repeat_id, matching_class, te_type, perc_div),
    kmer_freq_4
  )
  
  df_kmer_all_4 <- bind_rows(df_kmer_all_4, df_curr_kmer_4)
}
## Summary Table 4.1: Mean 4-mer Profile per Species ----
tbl_kmer_by_species_4 <- df_kmer_all_4 |>
  group_by(taxon) |>
  summarize(
    n_sequences = n(),
    mean_div = round(mean(perc_div, na.rm = TRUE), 2),
    across(
      where(is.numeric) & !c(n_sequences, mean_div, perc_div),
      \(x) round(mean(x, na.rm = TRUE), 5)
    )
  )
#JA# The most common overall is ATAT/TATA 
#JA# CACA/ACAC highest mean frequent in zimbabwensis
#JA# TGTG/GTGT highest mean frquency in nativa 
#JA# ATAT/TATA highest mean frequency in pseudospiralis

## Summary Table 4.2: Top 4-mers Abundant and Variable Across Species ----

tbl_top_variable_kmers_4 <- tbl_kmer_by_species_4 |>
  select(-n_sequences, -mean_div) |>
  pivot_longer(
    cols = -taxon,
    names_to = "kmer",
    values_to = "mean_freq"
  ) |>
  group_by(kmer) |>
  summarize(
    overall_mean = round(mean(mean_freq), 5),
    max_species_mean = round(max(mean_freq), 5),
    top_taxon = taxon[which.max(mean_freq)],
    sd_across_species = round(sd(mean_freq), 5),
    discrim_score = round(max_species_mean * sd_across_species, 8)
  ) |>
  arrange(desc(discrim_score))

print(head(tbl_top_variable_kmers_4, 15))
## Exploratory Plot 2: Top 6 Abundant and Variable 4-mers Across Species ----

top_6_kmers_4 <- tbl_top_variable_kmers_4$kmer[1:6]

p_kmer_explore_4 <- df_kmer_all_4 |>
  select(taxon, te_type, all_of(top_6_kmers_4)) |>
  pivot_longer(
    cols = all_of(top_6_kmers_4),
    names_to = "kmer",
    values_to = "freq"
  ) |>
  ggplot(aes(x = taxon, y = freq, fill = taxon)) +
  geom_boxplot(outlier.size = 0.4) +
  facet_wrap(~kmer, scales = "free_y") +
  scale_fill_viridis_d() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Top 6 Abundant and Species-Variable TE 4-mer Motifs",
    x = "Species (Taxon)",
    y = "4-mer Frequency",
    fill = "Taxon"
  )

p_kmer_explore_4

ggsave(
  "../output/p_kmer_explore_4.png",
  plot = p_kmer_explore_4,
  width = 12,
  height = 8
)
## Exploratory Plot 3: Compare top 4-mers and 6-mers by graphing against each other ----
df_abundance_4mer <- df_kmer_all_4 |>
  transmute(
    taxon,
    kmer_length = "4-mer",
    mean_freq = rowMeans(
      as.matrix(df_kmer_all_4[, top_6_kmers_4]),
      na.rm = TRUE
    )
  )

df_abundance_6mer <- df_kmer_all |>
  transmute(
    taxon,
    kmer_length = "6-mer",
    mean_freq = rowMeans(
      as.matrix(df_kmer_all[, top_6_kmers]),
      na.rm = TRUE
    )
  )

df_kmer_abundance_compare <- bind_rows(
  df_abundance_4mer,
  df_abundance_6mer
) |>
  mutate(
    taxon = factor(taxon, levels = taxon_names),
    kmer_length = factor(kmer_length, levels = c("4-mer", "6-mer"))
  )

p_kmer_abundance_compare <- df_kmer_abundance_compare |>
  ggplot(aes(x = taxon, y = mean_freq, fill = kmer_length)) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    outlier.size = 0.3
  ) +
  scale_fill_viridis_d() +
  scale_y_continuous(labels = scales::label_percent()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Comparison of 4-mer and 6-mer Abundance by Species",
    x = "Species (Taxon)",
    y = "Mean Frequency Across the Top 6 Motifs",
    fill = "Motif Length"
  )

p_kmer_abundance_compare

ggsave(
  "../output/p_kmer_abundance_compare.png",
  plot = p_kmer_abundance_compare,
  width = 12,
  height = 8
)

#JA# Next step would be to prepare the sequences for classification, we want to use the same fragment lengths for every sequence condition.
#JA# then combine filtered dataframes and models
#JA# consider using a hidden markov model or a nucleotide markov along side the random forest for unique analysis

## 6. Random Forest Classification -------
#comparing the 4-mers and 6-mers on the same sequences
Test_fraction <- 0.25 
number_of_trees <- 100 #see #JA time Note #MP: I lower down to 100 trees from Jordyn's og 500
random_seed <-6410
#shared sequence table for both 4 and 6 mers lenght

#JA# can someone check if theres a conflict between packages on their Computer ... if yes please visit my fork and add the section right after/labeled #CONFLICT FIX V1#
#JA# also let me know if teh conflict fix works 
##finish random forest
## Next step is Compare model performance.
#JA Time NOte# if we are on a time crunch change the number of trees from 500 to 100

## Random Forest -------

metadata_cols <- c("taxon", "repeat_id", "matching_class",
                   "te_type", "perc_div")

x_4 <- df_kmer_all_4 |>
  select(-all_of(metadata_cols))

y <- factor(df_kmer_all_4$taxon)

## 6.3 Training and Testing Split -------

set.seed(random_seed)

train_index <- sample(
  seq_len(nrow(x_4)),
  size = floor((1 - Test_fraction) * nrow(x_4))
)

train_index_rf <- train_index

x_train_4 <- x_4[train_index_rf, ]
x_test_4  <- x_4[-train_index_rf, ]


y_train <- y[train_index_rf]
y_test  <- y[-train_index_rf]

## 6.4 Random Forest Using 4-mers -------
number_of_trees <- 100

set.seed(random_seed)

rf_4 <- randomForest(
  x = x_train_4,
  y = y_train,
  ntree = number_of_trees,
)

print(rf_4)

## 6.5 Evaluate 4-mer Random Forest -------

pred_4 <- predict(rf_4, newdata = x_test_4)

cm_4 <- table(
  Actual = y_test,
  Predicted = pred_4
)

print(cm_4)

accuracy_4 <- mean(pred_4 == y_test)

print(accuracy_4)

## Normalize confusion matrix by actual taxon

cm_4_df <- as.data.frame(prop.table(cm_4, margin = 1))

## Generate heatmap

p_cm_4 <- ggplot(cm_4_df,
                 aes(x = Predicted, y = Actual, fill = Freq)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(labels = scales::label_percent()) +
  labs(
    title = "Taxon Classification Using 4-mer Frequencies",
    x = "Predicted Taxon",
    y = "Actual Taxon",
    fill = "Proportion"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p_cm_4)

ggsave(
  "../output/p_confusion_matrix_4mer.png",
  plot = p_cm_4,
  width = 10,
  height = 8,
  dpi = 300
)


## 7 Hidden  Markov Model ----------------------
#JA# adding explaination later
#7.1  data prep for HMM
df_seq_all_4 <- tibble() #JA# yes its blank on purpose
for (i in seq_along(df_list)) {
  df_curr <- df_list[[i]]
  df_curr <- df_curr |>
    filter(!is.na(nucl_seq)) #remove rows without sequences 
  df_curr <- df_curr |>
    mutate(
      taxon = taxon_names[i],
      nucl_seq2 = str_remove_all(nucl_seq, "^N+|N+$|-")
    ) #add species name 
  df_curr <- df_curr |>
    filter(
      str_count(nucl_seq2, "N") <=
        missing.data * str_count(nucl_seq),
      str_length(nucl_seq2) >= k_4
    )
   df_seq_curr <- df_curr |>
    select(
      taxon,
      repeat_id,
      sequence = nucl_seq2
    ) #remove unneccarry coumns for HMM
   df_seq_all_4 <- bind_rows(df_seq_all_4, df_seq_curr)
}


#7.2 Data split for HMM

#7.2 Data split for HMM
set.seed(random_seed) #(use the same set set seed as before)
train_index <- sample( #pick raqndom item
  seq_len(nrow(df_seq_all_4)),
  size = floor(
    (1 - Test_fraction) * nrow(df_seq_all_4)
  )
)

train_hmm <- df_seq_all_4[train_index, ] #train dataframe
test_hmm <- df_seq_all_4[-train_index, ] #dataframe

y_train_hmm <- factor(
  train_hmm$taxon,
  levels = taxon_names
)

y_test_hmm <- factor(
  test_hmm$taxon,
  levels = taxon_names
)

## 7.3 Training of Genome-Specific Hidden Markov Models -------

nucleotides <- c("A", "C", "G", "T", "|")

states <- c("State1", "State2")

hmm_models <- list()

for (taxon_name in taxon_names) {
  message("Training HMM for ", taxon_name) #JA# added this to save your mind. will send each taxon name during the loop while training
  # Get training sequences for this taxon. #JA# need to use same traing as before ABOVE
  taxon_sequences <- train_hmm |>
    filter(taxon == taxon_name) |>
    pull(sequence)
  
  # Remove unknown nucleotides.
  taxon_sequences <- gsub(
    "[^ACGT]",
    "",
    toupper(taxon_sequences)
  )
  
  taxon_sequences <- taxon_sequences[
    nchar(taxon_sequences) > 0
  ]
  
  # Separate independent TE seq.'s
  observations <- unlist(
    lapply(
      taxon_sequences,
      function(sequence) {
        c(
          strsplit(sequence, "")[[1]],
          "|"
        )
      }
    ),
    use.names = FALSE
  )
  
  # Remove separator
  observations <- observations[
    -length(observations)
  ]
  
  # Initial HMM probabilities
  hmm_start <- initHMM(
    States = states,
    Symbols = nucleotides,
    
    startProbs = c(0.5, 0.5),
    
    transProbs = matrix(
      c(0.9, 0.1,
        0.1, 0.9),
      nrow = 2,
      byrow = TRUE
    ),
    
    emissionProbs = matrix(
      c(0.30, 0.25, 0.20, 0.15, 0.10, #JA# the C stands forf combine
        0.15, 0.20, 0.25, 0.30, 0.10), #JA# These numbers are the probalities placed in the matrix
      nrow = 2, #JA# organizes into matrix with 2 row
      byrow = TRUE
    )
  )
  
  # Estimate HMM parameters #JA# this uses Baum-Welch
  hmm_fit <- baumWelch(
    hmm_start,
    observations,
    maxIterations = 50,
    pseudoCount = 0.1
  )
  
  # Save trained model.
  hmm_models[[taxon_name]] <- hmm_fit$hmm
}

# Inspect trained models
print(hmm_models)

#7.4 Test Sequences HMM----

get_log_likelihood <- function(model, sequence) {
  # Calculate how well the HMM fits the sequence.
  observations <- strsplit(sequence, "")[[1]]
  
  if (length(observations) == 0) {
    return(-Inf)
  }
  
  forward_probs <- HMM::forward(model, observations)
  
  final_probs <- forward_probs[
    ,
    ncol(forward_probs)
  ]
  
  max_prob <- max(final_probs)
  
  max_prob + log(
    sum(exp(final_probs - max_prob))
  )
}

# Score the test sequences.
predictions <- sapply(
  test_hmm$sequence,
  function(sequence) {
    sequence <- gsub(
      "[^ACGT]",
      "",
      toupper(sequence)
    )
    
    if (nchar(sequence) == 0) {
      return("Unclassified")
    }
    
    scores <- sapply(
      hmm_models,
      get_log_likelihood,
      sequence = sequence
    )
    
    names(scores)[which.max(scores)]
  }
)

pred_hmm <- factor(
  predictions,
  levels = c(taxon_names, "Unclassified")
)

print(pred_hmm)

#7.5 Accuracy evaluation---

cm_hmm <- table(
  Actual = y_test_hmm,
  Predicted = pred_hmm
)

print(cm_hmm)

accuracy_hmm <- mean(
  pred_hmm == as.character(y_test_hmm)
)

print(accuracy_hmm)

## Normalize confusion matrix by actual taxon

cm_hmm_df <- as.data.frame(
  prop.table(cm_hmm, margin = 1)
)

## Generate heatmap

p_cm_hmm <- ggplot(
  cm_hmm_df,
  aes(
    x = Predicted,
    y = Actual,
    fill = Freq
  )
) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Taxon Classification Using Hidden Markov Models",
    x = "Predicted Taxon",
    y = "Actual Taxon",
    fill = "Proportion"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

print(p_cm_hmm)

ggsave(
  "../output/p_confusion_matrix_hmm.png",
  plot = p_cm_hmm,
  width = 10,
  height = 8,
  dpi = 300
)

#7.6 compare the HMM and Random forest models
model_comparison <- tibble(
  Model = c(
    "Random Forest 4-mer",
    "Hidden Markov Model"
  ),
  Accuracy = c( #adds an accuracy column
    accuracy_4,
    accuracy_hmm
  )
)

print(model_comparison)


print(model_comparison)
#graph the comparison
ggplot(model_comparison, aes(x = Model, y = Accuracy, fill = Model)) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = scales::percent(Accuracy, accuracy = 0.1)),
    vjust = -0.5
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    expand = expansion(mult = c(0, 0.12))
  ) +
  labs(
    title = "Accuracy: Random Forest vs. Hidden Markov Model",
    x = NULL,
    y = "Accuracy"
  ) +
  theme_minimal() +
  theme(legend.position = "none")








