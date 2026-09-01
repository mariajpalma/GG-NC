
# Code to select resolutions with high stability and modularity.
# path in Mitla: /data3/PGC/blopez/PipelineResults/News/Reviews/Time
# path in metric modularity: IBD_leiden_5cM/Community_detection/Result_matrix_mod.txt
# path in metric ARI: IBD_leiden_5cM/Stability_metrics/Stability_ARI_summary.csv

# Metrics that share the same resolution

###############################################################################
# Select Leiden resolutions based on stability (ARI) and modularity
#
# Author: Yuridia Posadas
###############################################################################

library(dplyr)

###############################################################################
# Paths
###############################################################################

path <- "/Users/yuridiaposadas/Documents/Sohail_lab/Pipeline/best_res"

###############################################################################
# Read files
###############################################################################

IBD5_mod <-
  read.table(file.path(path, "Result_matrix_mod_IBD5.txt"),
             header = TRUE,
             sep = ",")

IBD5_ARI <-
  read.table(file.path(path, "Stability_ARI_summary_IBD5.csv"),
             header = TRUE,
             sep = ",")

###############################################################################
# 1. Calculate the mean ARI for each Leiden resolution
###############################################################################

ARI_summary <-
  IBD5_ARI %>%
  group_by(lambda) %>%
  summarise(
    ARI = mean(value, na.rm = TRUE)
  ) %>%
  mutate(
    Step = row_number(),
    Resolution = log10(lambda),
  ) %>%
  select(
    Step,
    lambda,
    Resolution,
    ARI
  )

###############################################################################
# 2. Add modularity and number of communities
#
# Assumes that both files are ordered according to the same resolutions.
###############################################################################

Results <-
  ARI_summary %>%
  mutate(
    Modularity = IBD5_mod$mod,
    Num_comms  = IBD5_mod$sum_comms
  )

###############################################################################
# 3. Rank ARI and modularity
#
# Rank 1 = highest value
###############################################################################

Results <-
  Results %>%
  mutate(
    Rank_ARI        = rank(-ARI, ties.method = "first"),
    Rank_Modularity = rank(-Modularity, ties.method = "first")
  )

###############################################################################
# 4. Calculate combined metrics
#
# Score:
#   Mean of ARI and modularity ranks.
#   Lower values indicate a better overall compromise.
## There is a small drawback to this score: a resolution with Rank_ARI = 1 
# and Rank_Modularity = 20 will have the same score (=10.5) as one with 
# Rank_ARI = 10 and Rank_Modularity = 11, although the latter represents 
# a much more balanced compromise.
#
# Max_rank:
#   Worst rank between ARI and modularity.
#   Penalizes solutions that perform poorly in either metric.
###############################################################################

Results <-
  Results %>%
  mutate(
    Score    = (Rank_ARI + Rank_Modularity) / 2,
    Max_rank = pmax(Rank_ARI, Rank_Modularity)
  ) %>%
  arrange(Score, Max_rank)

# The best way to choose would be in the following order of importance:
# A low Rank_Ari (which promises high congruence in community formation),
# a low Score and Max_rank (which help maximize both ARI and modularity),
# and checking that the number of communities is manageable.


###############################################################################
# 5. Save results
###############################################################################

write.csv(
  Results,
  file.path(path, "Resolution_ranking_IBD5.csv"),
  row.names = FALSE
)

###############################################################################
# 6. Filter Leiden resolutions
###############################################################################

###############################################################################
# Filter Leiden resolutions
#
# All filter arguments are optional.
# Each argument must be a vector of length two:
# c(minimum, maximum)
#
# Examples:
#
# filter_resolutions(Results,
#                    ARI_range = c(0.95, 1))
#
# filter_resolutions(Results,
#                    Rank_ARI_range = c(1,5),
#                    Score_range = c(1,3))
#
# filter_resolutions(Results,
#                    Modularity_range = c(0.82,1),
#                    Max_rank_range = c(1,10))
#
# Arguments left as NULL are ignored.
###############################################################################

filter_resolutions <- function(data,
                               ARI_range = NULL,
                               Modularity_range = NULL,
                               Rank_ARI_range = NULL,
                               Rank_Modularity_range = NULL,
                               Score_range = NULL,
                               Max_rank_range = NULL,
                               Num_comms_range = NULL){
  
  results <- data
  
  if(!is.null(ARI_range)){
    results <- results %>%
      dplyr::filter(
        .data$ARI >= ARI_range[1],
        .data$ARI <= ARI_range[2]
      )
  }
  
  if(!is.null(Modularity_range)){
    results <- results %>%
      dplyr::filter(
        .data$Modularity >= Modularity_range[1],
        .data$Modularity <= Modularity_range[2]
      )
  }
  
  if(!is.null(Rank_ARI_range)){
    results <- results %>%
      dplyr::filter(
        .data$Rank_ARI >= Rank_ARI_range[1],
        .data$Rank_ARI <= Rank_ARI_range[2]
      )
  }
  
  if(!is.null(Rank_Modularity_range)){
    results <- results %>%
      dplyr::filter(
        .data$Rank_Modularity >= Rank_Modularity_range[1],
        .data$Rank_Modularity <= Rank_Modularity_range[2]
      )
  }
  
  if(!is.null(Score_range)){
    results <- results %>%
      dplyr::filter(
        .data$Score >= Score_range[1],
        .data$Score <= Score_range[2]
      )
  }
  
  if(!is.null(Max_rank_range)){
    results <- results %>%
      dplyr::filter(
        .data$Max_rank >= Max_rank_range[1],
        .data$Max_rank <= Max_rank_range[2]
      )
  }
  
  if(!is.null(Num_comms_range)){
    results <- results %>%
      dplyr::filter(
        .data$Num_comms >= Num_comms_range[1],
        .data$Num_comms <= Num_comms_range[2]
      )
  }
  
  results
}

results_filtered <- filter_resolutions(Results,
                                       ARI_range = c(0.90,1),
                                       Modularity_range = c(0.8,1),
                                       Num_comms_range = c(1,20))

write.csv(
  results_filtered,
  file.path(path, "Resolution_filtered_ranking_IBD5.csv"),
  row.names = FALSE
)
