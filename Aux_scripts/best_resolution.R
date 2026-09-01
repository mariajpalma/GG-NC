###############################################################################
# Create a ranking of Leiden resolutions based on stability (ARI) and
# modularity.
#
# This function:
#   1. Reads the ARI stability summary and modularity files.
#   2. Computes the mean ARI for each Leiden resolution.
#   3. Adds modularity and number of detected communities.
#   4. Ranks resolutions according to ARI and modularity (The smaller it is, the better.).
#   5. Computes two combined metrics:
#        - Score: mean of ARI and modularity ranks (The smaller it is, the better.).
#        - Max_rank: worst rank between the two metrics (The smaller it is, the better.).
#   6. Optionally saves the resulting ranking table.
#
# Arguments
# ----------
# path : Character string.
#     Directory containing the input files.
#
# ari_file : Character string.
#     File containing the ARI stability summary.
#
# mod_file : Character string.
#     File containing the modularity summary.
#
# save_results : Logical.
#     If TRUE, writes the ranking table to disk.
#
# output_file : Character string.
#     Name of the output CSV file.
#
# Returns
# -------
# A data frame containing the ranking of Leiden resolutions.
###############################################################################

# Code to select resolutions with high stability and modularity.
# path in Mitla: /data3/PGC/blopez/PipelineResults/News/Reviews/Time
# path in metric modularity: IBD_leiden_5cM/Community_detection/Result_matrix_mod.txt
# path in metric ARI: IBD_leiden_5cM/Stability_metrics/Stability_ARI_summary.csv


create_resolution_ranking <- function(
    path,
    ari_file = "Stability_ARI_summary_IBD5.csv",
    mod_file = "Result_matrix_mod_IBD5.txt",
    save_results = TRUE,
    output_file = "Resolution_ranking_IBD5.csv"){
  
  library(dplyr)
  
  #############################################################################
  # Read files
  #############################################################################
  
  IBD_mod <-
    read.table(file.path(path, mod_file),
               header = TRUE,
               sep = ",")
  
  IBD_ARI <-
    read.table(file.path(path, ari_file),
               header = TRUE,
               sep = ",")
  
  #############################################################################
  # 1. Calculate the mean ARI for each Leiden resolution
  #############################################################################
  
  ARI_summary <-
    IBD_ARI %>%
    group_by(lambda) %>%
    summarise(
      ARI = mean(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      Step = row_number(),
      Resolution = log10(lambda)
    ) %>%
    select(
      Step,
      lambda,
      Resolution,
      ARI
    )
  
  #############################################################################
  # 2. Add modularity and number of communities
  #
  # Assumes that both files are ordered according to the same resolutions.
  #############################################################################
  
  Results <-
    ARI_summary %>%
    mutate(
      Modularity = IBD_mod$mod,
      Num_comms  = IBD_mod$sum_comms
    )
  
  #############################################################################
  # 3. Rank ARI and modularity
  #
  # Rank 1 = highest value.
  #############################################################################
  
  Results <-
    Results %>%
    mutate(
      Rank_ARI        = rank(-ARI, ties.method = "first"),
      Rank_Modularity = rank(-Modularity, ties.method = "first")
    )
  
  #############################################################################
  # 4. Calculate combined metrics
  #
  # Score:
  #   Mean of ARI and modularity ranks.
  #   Lower values indicate a better overall compromise.
  #
  #   There is a small drawback to this score: a resolution with
  #   Rank_ARI = 1 and Rank_Modularity = 20 has the same score
  #   as one with Rank_ARI = 10 and Rank_Modularity = 11,
  #   although the latter represents a much more balanced solution.
  #
  # Max_rank:
  #   Worst rank between ARI and modularity.
  #   Penalizes solutions that perform poorly in either metric.
  #############################################################################
  
  Results <-
    Results %>%
    mutate(
      Score    = (Rank_ARI + Rank_Modularity) / 2,
      Max_rank = pmax(Rank_ARI, Rank_Modularity)
    ) %>%
    arrange(Score, Max_rank)
  
  # The best way to choose a resolution is generally to prioritize:
  #   1. A low Rank_ARI (high partition stability).
  #   2. Low Score and Max_rank (good balance between stability
  #      and modularity).
  #   3. A manageable number of detected communities.
  
  #############################################################################
  # 5. Save results (optional)
  #############################################################################
  
  if(save_results){
    
    write.csv(
      Results,
      file.path(path, output_file),
      row.names = FALSE
    )
    
  }
  
  return(Results)
  
}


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
                               path,
                               filtered_file_name,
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
  
  write.csv(
    results,
    file.path(path, filtered_file_name),
    row.names = FALSE
  )
  
  results
}



###############################################################################
##                                   SCRIPT                                  ##
###############################################################################

# IBD5

ranking <- create_resolution_ranking(
    path = "/Users/yuridiaposadas/Documents/Sohail_lab/Pipeline/best_res",
    ari_file = "Stability_ARI_summary_IBD5.csv",
    mod_file = "Result_matrix_mod_IBD5.txt",
    save_results = TRUE,
    output_file = "Resolution_ranking_IBD5.csv")

results_filtered <- filter_resolutions(data = ranking,
                                       path = "/Users/yuridiaposadas/Documents/Sohail_lab/Pipeline/best_res",
                                       filtered_file_name = "Filtered_Resolution_ranking_IBD5.csv",
                                       ARI_range = c(0.90,1),
                                       Modularity_range = c(0.8,1),
                                       Num_comms_range = c(1,20))


# IBD2

ranking <- create_resolution_ranking(
  path = "/Users/yuridiaposadas/Documents/Sohail_lab/Pipeline/best_res",
  ari_file = "Stability_ARI_summary_IBD2.csv",
  mod_file = "Result_matrix_mod_IBD2.txt",
  save_results = TRUE,
  output_file = "Resolution_ranking_IBD2.csv")

results_filtered <- filter_resolutions(data = ranking,
                                       path = "/Users/yuridiaposadas/Documents/Sohail_lab/Pipeline/best_res",
                                       filtered_file_name = "Filtered_Resolution_ranking_IBD2.csv",
                                       ARI_range = c(0.90,1),
                                       Modularity_range = c(0.4,1),
                                       Num_comms_range = c(1,20))

# GRMr

ranking <- create_resolution_ranking(
  path = "/Users/yuridiaposadas/Documents/Sohail_lab/Pipeline/best_res",
  ari_file = "Stability_ARI_summary_GRMr.csv",
  mod_file = "Result_matrix_mod_GRMr.txt",
  save_results = TRUE,
  output_file = "Resolution_ranking_GRMr.csv")

results_filtered <- filter_resolutions(data = ranking,
                                       path = "/Users/yuridiaposadas/Documents/Sohail_lab/Pipeline/best_res",
                                       filtered_file_name = "Filtered_Resolution_ranking_GRMr.csv",
                                       ARI_range = c(0.90,1),
                                       Modularity_range = c(0.4,1),
                                       Num_comms_range = c(1,20))

# GRMc

ranking <- create_resolution_ranking(
  path = "/Users/yuridiaposadas/Documents/Sohail_lab/Pipeline/best_res",
  ari_file = "Stability_ARI_summary_GRMc.csv",
  mod_file = "Result_matrix_mod_GRMc.txt",
  save_results = TRUE,
  output_file = "Resolution_ranking_GRMc_2.csv")

results_filtered <- filter_resolutions(data = ranking,
                                       path = "/Users/yuridiaposadas/Documents/Sohail_lab/Pipeline/best_res/",
                                       filtered_file_name = "Filtered_Resolution_ranking_GRMc_2.csv",
                                       ARI_range = c(0.90,1),
                                       Modularity_range = c(0.2,1),
                                       Num_comms_range = c(1,20))
