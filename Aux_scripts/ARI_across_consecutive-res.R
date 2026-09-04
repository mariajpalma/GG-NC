#!/usr/bin/env Rscript

# ============================================================
# ARI stability analysis across consecutive resolutions
# ============================================================
#
# Description:
# This script calculates the Adjusted Rand Index (ARI) between
# consecutive rows of a community-assignment matrix.
#
# Each row of the input matrix should represent the community
# assignments of individuals at a given resolution, and each
# column should represent an individual.
#
# The script produces a line plot showing the ARI between each
# pair of consecutive resolutions.
#
# Usage:
#   Rscript ARI_across_resolutions.R <matrix_file>
#
# Example:
#   Rscript ARI_across_resolutions.R Result_matrix_raw.txt
#
# Input:
#   A comma-separated matrix without column names or row names.
#
# Output:
#   A PDF file containing the ARI stability plot. The output file
#   is saved in the same directory as the input matrix.
#
# Required packages:
#   aricode
#   ggplot2
#
# ============================================================


# ----------------------------
# 1. Parse command-line argument
# ----------------------------

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1) {
  stop(
    "Usage: Rscript ARI_across_resolutions.R <matrix_file>\n",
    "Example: Rscript ARI_across_resolutions.R Result_matrix_raw.txt"
  )
}

matrix_file <- args[1]

if (!file.exists(matrix_file)) {
  stop("Input file does not exist: ", matrix_file)
}


# ----------------------------
# 2. Load required packages
# ----------------------------

if (!requireNamespace("aricode", quietly = TRUE)) {
  stop("Package 'aricode' is required. Install it with install.packages('aricode').")
}

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' is required. Install it with install.packages('ggplot2').")
}

library(aricode)
library(ggplot2)


# ----------------------------
# 3. Read the input matrix
# ----------------------------

# The input file is expected to be comma-separated and contain
# no header or row names.
matrix_original <- read.csv(
  matrix_file,
  sep = ",",
  header = FALSE
)

# Convert the data frame to a matrix to ensure compatibility
# with the ARI function.
matriz <- as.matrix(matrix_original)


# ----------------------------
# 4. Calculate ARI between
#    consecutive resolutions
# ----------------------------

n_rows <- nrow(matriz)

if (n_rows < 2) {
  stop("The input matrix must contain at least two rows.")
}

ari_results <- numeric(n_rows - 1)
resolution_pairs <- character(n_rows - 1)

for (i in 1:(n_rows - 1)) {

  # Extract community assignments for two consecutive resolutions.
  vector_r1 <- matriz[i, ]
  vector_r2 <- matriz[i + 1, ]

  # Calculate the Adjusted Rand Index.
  ari_results[i] <- ARI(vector_r1, vector_r2)

  # Label the pair of consecutive resolutions.
  resolution_pairs[i] <- paste0(
    "Res ", i, " vs Res ", i + 1
  )
}


# ----------------------------
# 5. Create data frame
#    for plotting
# ----------------------------

plot_data <- data.frame(
  Comparison = factor(
    resolution_pairs,
    levels = resolution_pairs
  ),
  ARI = ari_results
)


# ----------------------------
# 6. Generate the plot
# ----------------------------

p <- ggplot(
  plot_data,
  aes(x = Comparison, y = ARI, group = 1)
) +
  geom_line(
    color = "#2c7bb6",
    linewidth = 1
  ) +
  geom_point(
    color = "#d7191c",
    size = 3
  ) +
  ylim(
    min(0, min(plot_data$ARI) - 0.1),
    1.05
  ) +
  theme_minimal() +
  labs(
    title = "Stability among consecutive resolutions",
    x = "Comparison among resolutions",
    y = "Adjusted Rand Index (ARI)"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      face = "bold"
    ),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      color = "gray40"
    )
  )


# ----------------------------
# 7. Save the plot
# ----------------------------

output_file <- file.path(
  dirname(matrix_file),
  "ARI_across_consecutive_resolutions.pdf"
)

ggsave(
  filename = output_file,
  plot = p,
  width = 10,
  height = 6
)

message("ARI stability plot saved to: ", output_file)
