library(dplyr)
library(ggplot2)
library(tidyr)
library(textshape)
library(conflicted)

conflicts_prefer(dplyr::select)
conflicts_prefer(dplyr::filter)

# Load data using the same sources as your first two codes
protein_coding <- read.csv("data/protein_coding_RESUBMISSION.csv")
transcript_unique <- read.csv("data/discordant_RESUBMISSION.csv")  # discordant transcripts
transcript_correlation_all <- read.csv("data/correlated_RESUBMISSION.csv")  # correlated transcripts

# Load ChIP-seq data (from first code)
Kenny <- read.csv("data/Kenny.csv")
Laurette <- read.csv("data/Laurette.csv")
Louph <- read.csv("data/Louphrasitthiphol.csv")

# Standardize transcript IDs in ChIP-seq data
standardize_transcripts <- function(df) {
  df %>%
    dplyr::rename(transcript_id = transcriptId) %>%
    dplyr::mutate(transcript_id = sub("\\.\\d+$", "", transcript_id))
}

Kenny <- standardize_transcripts(Kenny)
Laurette <- standardize_transcripts(Laurette)
Louph <- standardize_transcripts(Louph)

# Filter for promoter peaks (<=1kb)
filter_promoters <- function(df) {
  df %>%
    dplyr::filter(annotation == "Promoter (<=1kb)") %>%
    dplyr::select(transcript_id, annotation)
}

Kenny_promoters <- filter_promoters(Kenny)
Laurette_promoters <- filter_promoters(Laurette)
Louph_promoters <- filter_promoters(Louph)

# Load knockdown data (from second code)
PRJEB30337 <- read.csv("data/PRJEB30337_TPM.csv")
GSE163646 <- read.csv("data/GSE_163646_kallisto_transcript_TPM.csv")
Henja <- read.csv("data/Henja_TPM.csv")
GSE283655 <- read.csv("data/GSE283655_kallisto_transcript_TPM.csv")

# Clean transcript IDs
Henja$transcript_id <- sub("\\.\\d+$", "", Henja$transcript_id)
PRJEB30337$transcript_id <- sub("\\.\\d+$", "", PRJEB30337$transcript_id)

# Merge all knockdown datasets
merged_siMITF <- Reduce(function(x, y) merge(x, y, by = "transcript_id", all = TRUE),
                        list(PRJEB30337, GSE163646, Henja, GSE283655))

# Define sample groups for knockdown analysis
PRJEB30337_con <- c("ERR3013912", "ERR3013913")
PRJEB30337_siMITF <- c("ERR3013908", "ERR3013909")
GSE163646_CON <- c("SRR13282348", "SRR13282350")
GSE163646_siMITF <- c("SRR13282352", "SRR13282353")
GSE283655_con <- c("SRR31631254", "SRR31631258", "SRR31631262")
GSE283655_siMITF <- c("SRR31631252", "SRR31631256", "SRR31631260")
Henja_con <- c("SRR7346993", "SRR7346994")
Henja_siMITF <- c("SRR7346991", "SRR7346992")

# Calculate mean TPM per group
mean_expr_df <- merged_siMITF %>%
  mutate(
    PRJEB30337_CON_mean = rowMeans(dplyr::select(., all_of(PRJEB30337_con)), na.rm = TRUE),
    PRJEB30337_siMITF_mean = rowMeans(dplyr::select(., all_of(PRJEB30337_siMITF)), na.rm = TRUE),
    GSE163646_CON_mean = rowMeans(dplyr::select(., all_of(GSE163646_CON)), na.rm = TRUE),
    GSE163646_siMITF_mean = rowMeans(dplyr::select(., all_of(GSE163646_siMITF)), na.rm = TRUE),
    GSE283655_CON_mean = rowMeans(dplyr::select(., all_of(GSE283655_con)), na.rm = TRUE),
    GSE283655_siMITF_mean = rowMeans(dplyr::select(., all_of(GSE283655_siMITF)), na.rm = TRUE),
    Henja_CON_mean = rowMeans(dplyr::select(., all_of(Henja_con)), na.rm = TRUE),
    Henja_siMITF_mean = rowMeans(dplyr::select(., all_of(Henja_siMITF)), na.rm = TRUE)
  ) %>%
  dplyr::select(transcript_id, PRJEB30337_CON_mean, PRJEB30337_siMITF_mean,
                GSE163646_CON_mean, GSE163646_siMITF_mean,
                GSE283655_CON_mean, GSE283655_siMITF_mean,
                Henja_CON_mean, Henja_siMITF_mean)

# Compute knockdown ratios
ratio_df <- mean_expr_df %>%
  mutate(
    PRJEB30337_ratio = PRJEB30337_siMITF_mean / PRJEB30337_CON_mean,
    GSE163646_ratio = GSE163646_siMITF_mean / GSE163646_CON_mean,
    GSE283655_ratio = GSE283655_siMITF_mean / GSE283655_CON_mean,
    Henja_ratio = Henja_siMITF_mean / Henja_CON_mean
  ) %>%
  dplyr::select(transcript_id, PRJEB30337_ratio, GSE163646_ratio,
                GSE283655_ratio, Henja_ratio) %>%
  filter(if_all(-transcript_id, is.finite))

# Calculate average knockdown across datasets
avg_knockdown_df <- ratio_df %>%
  mutate(avg_knockdown = rowMeans(dplyr::select(., -transcript_id), na.rm = TRUE)) %>%
  dplyr::select(transcript_id, avg_knockdown)

# Create comprehensive annotation dataset
transcript_annotation <- expand.grid(
  transcript_id = unique(c(protein_coding$transcript_id, 
                           transcript_unique$transcript_id,
                           transcript_correlation_all$transcript_id)),
  stringsAsFactors = FALSE
)

# Count actual number of peaks per transcript in each dataset
kenny_peak_counts <- Kenny_promoters %>%
  group_by(transcript_id) %>%
  summarise(kenny_peak = n(), .groups = "drop")

laurette_peak_counts <- Laurette_promoters %>%
  group_by(transcript_id) %>%
  summarise(laurette_peak = n(), .groups = "drop")

louph_peak_counts <- Louph_promoters %>%
  group_by(transcript_id) %>%
  summarise(louph_peak = n(), .groups = "drop")

# Add ChIP-seq peak counts (actual counts, not just 0/1)
transcript_annotation <- transcript_annotation %>%
  left_join(kenny_peak_counts, by = "transcript_id") %>%
  left_join(laurette_peak_counts, by = "transcript_id") %>%
  left_join(louph_peak_counts, by = "transcript_id") %>%
  mutate(
    kenny_peak = replace_na(kenny_peak, 0),
    laurette_peak = replace_na(laurette_peak, 0),
    louph_peak = replace_na(louph_peak, 0),
    MITF_peak_n = kenny_peak + laurette_peak + louph_peak
  )

# Add average knockdown data
transcript_annotation <- left_join(transcript_annotation, avg_knockdown_df, by = "transcript_id")

# Add group labels using the same logic as your first two codes
transcript_annotation <- transcript_annotation %>%
  mutate(group = case_when(
    transcript_id %in% transcript_unique$transcript_id ~ "Discordant",
    transcript_id %in% transcript_correlation_all$transcript_id ~ "Correlation", 
    transcript_id %in% protein_coding$transcript_id ~ "All",
    TRUE ~ "Other"
  )) %>%
  filter(group %in% c("All", "Correlation", "Discordant"))  # Keep only the main groups

# Show distribution of total MITF peaks for transcripts found in each dataset
combined_table <- transcript_annotation %>%
  filter(group %in% c("Correlation", "Discordant")) %>%
  pivot_longer(cols = c(kenny_peak, laurette_peak, louph_peak),
               names_to = "Dataset",
               values_to = "peak_count") %>%
  mutate(Dataset = case_when(
    Dataset == "kenny_peak" ~ "Kenny",
    Dataset == "laurette_peak" ~ "Laurette",
    Dataset == "louph_peak" ~ "Louph"
  )) %>%
  # Only analyze transcripts that have at least one peak in this specific dataset
  filter(peak_count > 0) %>%
  distinct(Dataset, transcript_id, group, MITF_peak_n) %>%
  # Group by the total number of peaks across all datasets
  group_by(Dataset, group, MITF_peak_n) %>%
  summarise(n_transcripts = n(), .groups = "drop") %>%
  pivot_wider(names_from = MITF_peak_n,
              values_from = n_transcripts,
              values_fill = 0,
              names_prefix = "Peaks_") %>%
  mutate(Total = rowSums(select(., starts_with("Peaks_"))))

View(combined_table)

###############

# Count transcripts with >1 peak in each individual dataset
multiple_peaks_per_dataset <- transcript_annotation %>%
  filter(group %in% c("Correlation", "Discordant")) %>%
  pivot_longer(cols = c(kenny_peak, laurette_peak, louph_peak),
               names_to = "Dataset",
               values_to = "peak_count") %>%
  mutate(Dataset = case_when(
    Dataset == "kenny_peak" ~ "Kenny",
    Dataset == "laurette_peak" ~ "Laurette",
    Dataset == "louph_peak" ~ "Louph"
  )) %>%
  mutate(peak_category = case_when(
    peak_count == 0 ~ "No_Peak",
    peak_count == 1 ~ "One_Peak",
    peak_count > 1 ~ "Multiple_Peaks"
  )) %>%
  group_by(Dataset, group, peak_category) %>%
  summarise(n_transcripts = n(), .groups = "drop") %>%
  pivot_wider(names_from = peak_category,
              values_from = n_transcripts,
              values_fill = 0) %>%
  mutate(Total = No_Peak + One_Peak + Multiple_Peaks,
         Percent_Multiple = round(100 * Multiple_Peaks / Total, 1))

View(multiple_peaks_per_dataset)

# Summary: just show those with multiple peaks
multiple_peaks_summary <- transcript_annotation %>%
  filter(group %in% c("Correlation", "Discordant")) %>%
  group_by(group) %>%
  summarise(
    Kenny_multiple = sum(kenny_peak > 1),
    Laurette_multiple = sum(laurette_peak > 1),
    Louph_multiple = sum(louph_peak > 1),
    Total_transcripts = n(),
    .groups = "drop"
  )


View(multiple_peaks_summary)
