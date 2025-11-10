# discordant-transcript-resubmission
See instructions below for running code.

# Analysis Flow/Steps:

1. NEWEST_CCLE: Download raw datafiles to `NEWEST_CCLE/CoCor_Data_sets/Original_data`
   * Gene CCLE data:  https://depmap.org/portal/data_page/?tab=allData > DepMap Public 24Q4 Files > OmicsExpressionProteinCodingGenesTPMLogp1BatchCorrected.csv
   * Transcript CCLE Log2 transformed expression data:  https://depmap.org/portal/data_page/?tab=allData > DepMap Public 24Q4 Files > OmicsExpressionTranscriptsTPMLogp1Profile.csv
   * Transcript CCLE read count data:  https://depmap.org/portal/data_page/?tab=allData > DepMap Public 24Q4 Files > OmicsExpressionGenesExpectedCountProfile.csv
2. NEWEST_CCLE:
   * Transcript and gene expression data is cleaned in `NEWEST_CCLE/CoCor_Data_sets/Clean_Newest_CCLE_Melanoma_Expression.R`
   * `NEWEST_CCLE/Spearman_Pearson_calculation.R` generates correlations
   * `NEWEST_CCLE/Cleaning_correlation_lists.R` uses those correlations to generate `human_transcript_gene_map.csv`
   * Discordant and correlated transcripts are idenitified in `NEWEST_CCLE/CoCor_CCLE.R` - where we calculate correlation values (pearson + spearman) between transcripts and `ENST00000394351`/MITF 
      * FDR values are also calculated using CoCor - [cocor.dep.groups.overlap](https://cran.r-project.org/web/packages/cocor/cocor.pdf)
      * The script exports `CoCor_final_list_protein_coding.csv` which consists of transcripts that have:
         * Transcript-MITF correlation (pearson or spearman) >=0.5
         * Gene-MITF correlation (pearson or spearman) <= 0.05
         * FDR p-value < 0.05
         * `transcript_type` = protein_coding
      * This list is the **discordant transcripts** from the CCLE data
      * We continue identifying discordant transcripts using `Tsoi` data
3. Tsoi:
   * In `NEWEST_CCLE/CCLE_Tsoi_final_discordant.R`
   * Tsoi datasets are imported and organized
   * Tsoi correlations are calculated (pearson + spearman)
   * Transcripts are filtered to only those correlated with MITF (>= 0.5 for either pearson or spearman)
   * We find the overlap between the Tsoi correlated with the CCLE discordant transcripts with Tsoi correlated transcripts to make final list
   * This gives us our pre-filtered list of discordant transcripts for CCLE and Tsoi (`CCLE_Tsoi_discordant_protein_coding.csv`)
4. NEWEST_CCLE:
   * We then identify **"MITF-Correlated"** transcripts in `NEWEST_CCLE/MITF_correlated_final.R`
      * Here, we take transcripts from CCLE and Tsoi where Pearson or Spearman >= 0.5 (these correlations were calculated in the previous steps)
      * Then combine CCLE + Tsoi lists into one, and export as a pre-filtered list of correlated transcripts called `final_MITF_correlated.csv`
   * In `NEWEST_CCLE/Filter_low_expressed`, we run the filtering logic `>10 count in >=25% of samples` on 3 lists:
      * `NEWEST_CCLE/Filter_low_expressed/filter_discordant.R`
      * `NEWEST_CCLE/Filter_low_expressed/filter_correlated.R`
      * `NEWEST_CCLE/Filter_low_expressed/filter_protein_coding.R`
   * That gives us the final 3 lists of transcripts we'll use to create Figures
5. Resubmission_Figures:
   * In this folder, we create the Supplementary Figures and Tables in the paper
   * To create these Figures, the user will need to copy specific .csv
