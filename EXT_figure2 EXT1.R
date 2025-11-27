setwd("C:\\Users\\jlr10\\OneDrive - North-Eastern Federal University in Yakutsk\\A-IM-G(20)\\НИЛ\\2025 съезд генетиков")

library(jsonlite)
library(ggnewscale)
library(scales)
library(reshape2)
library(ggplot2)

data_0 <- fromJSON("prot_ext/fold_gen25_ext1/fold_gen25_ext1_full_data_0.json")
matrix_data_list_0 <- data_0["pae"]
matrix_data_0 <- matrix(unlist(matrix_data_list_0), nrow = 746, ncol = 746)

data_1 <- fromJSON("prot_ext/fold_gen25_ext1/fold_gen25_ext1_full_data_1.json")
matrix_data_list_1 <- data_1["pae"]
matrix_data_1 <- matrix(unlist(matrix_data_list_1), nrow = 746, ncol = 746)

data_2 <- fromJSON("prot_ext/fold_gen25_ext1/fold_gen25_ext1_full_data_2.json")
matrix_data_list_2 <- data_2["pae"]
matrix_data_2 <- matrix(unlist(matrix_data_list_2), nrow = 746, ncol = 746)

data_3 <- fromJSON("prot_ext/fold_gen25_ext1/fold_gen25_ext1_full_data_3.json")
matrix_data_list_3 <- data_3["pae"]
matrix_data_3 <- matrix(unlist(matrix_data_list_3), nrow = 746, ncol = 746)

data_4 <- fromJSON("prot_ext/fold_gen25_ext1/fold_gen25_ext1_full_data_4.json")
matrix_data_list_4 <- data_4["pae"]
matrix_data_4 <- matrix(unlist(matrix_data_list_4), nrow = 746, ncol = 746)

###
# mean
matrix_data <- (matrix_data_0 + matrix_data_1 + matrix_data_2 + 
                  matrix_data_3 + matrix_data_4) / 5

###

rownames(matrix_data) <- 1:nrow(matrix_data)
colnames(matrix_data) <- 1:ncol(matrix_data)

EXT1_in_for_EXT2 <- c(6, 9, 10, 13, 14, 17, 20, 21, 24, 53, 54, 55, 56, 57, 58, 
                      59, 60, 62, 63, 64, 65, 66, 68, 74, 75, 76, 78, 81, 82, 
                      83, 86, 93, 97, 99, 101, 106, 223, 224, 228, 229, 251, 
                      252, 253, 254, 255, 256, 362, 363, 373, 375, 376, 379, 
                      380, 381, 382, 383, 384, 385, 388, 391, 392, 395, 396, 
                      399, 402, 403, 406, 409, 410, 436, 437, 438, 439, 440, 
                      441, 442, 443, 446, 448, 459, 460, 461, 463, 464, 470, 
                      471, 472, 473, 577, 580, 581, 584, 594, 612, 613, 614, 
                      615, 616, 665, 666, 667, 668, 671, 672, 674, 718, 720, 
                      721, 722, 723, 724, 725, 726, 727, 728, 729, 730, 731, 
                      732, 733, 737, 738, 739, 740)
EXT1_PV <- c(2, 3, 644, 134, 268, 140, 270, 271, 400, 529, 280, 537, 545, 164,
             294, 39, 41, 554, 427, 562, 436, 440, 316, 191, 575, 67, 707, 198, 
             454, 72, 203, 331, 335, 466, 339, 340, 341, 725, 343, 344, 473, 
             346, 220, 477, 739, 356, 355, 486, 490, 235, 496, 113, 370, 627,
             373, 377)
EXT1_PV_340 <- c(340)

############################

modified_matrix_1 <- matrix(30, nrow = 746, ncol = 746)
modified_matrix_2 <- matrix(30, nrow = 746, ncol = 746)

# Modify matrices for each target position list
modify_matrix <- function(matrix_data, target_position_list, modified_matrix) {
  for (target_position in target_position_list) {
    closest_rows <- which(matrix_data[target_position, ] < 2)
    closest_cols <- which(matrix_data[, target_position] < 2)
    closest_both <- intersect(closest_rows, closest_cols)
    modified_matrix[closest_both, closest_both] <- matrix_data[closest_both, closest_both]
  }
  return(modified_matrix)
}

# FILTER WUTH 2 FOR PATHOGEN VAR ----- CHOOSE
modify_matrix_pv <- function(matrix_data, target_position_list, modified_matrix) {
  for (target_position in target_position_list) {
    closest_rows <- which(matrix_data[target_position, ] < 2)
    closest_cols <- which(matrix_data[, target_position] < 2)
    closest_both <- intersect(closest_rows, closest_cols)
    modified_matrix[closest_both, closest_both] <- matrix_data[closest_both, closest_both]
  }
  return(modified_matrix)
}
# FILTER WUTH 5 FOR PATHOGEN VAR ----- CHOOSE
modify_matrix_pv <- function(matrix_data, target_position_list, modified_matrix) {
  for (target_position in target_position_list) {
    closest_rows <- which(matrix_data[target_position, ] < 5)
    closest_cols <- which(matrix_data[, target_position] < 5)
    closest_both <- intersect(closest_rows, closest_cols)
    modified_matrix[closest_both, closest_both] <- matrix_data[closest_both, closest_both]
  }
  return(modified_matrix)
}


# Modify matrices for each target position list

modified_matrix_1 <- modify_matrix(matrix_data, EXT1_in_for_EXT2, modified_matrix_1)
modified_matrix_2 <- modify_matrix_pv(matrix_data, EXT1_PV, modified_matrix_2)

#################################################### FOR PAE CONNECTION for py
# Find row and column numbers with values less than 30
rows_less_than_30 <- which(rowSums(modified_matrix_1 < 30) > 0)
cols_less_than_30 <- which(colSums(modified_matrix_1 < 30) > 0)

# Combine row and column numbers into a single vector
all_numbers <- c(rows_less_than_30, cols_less_than_30)

# Get unique numbers
unique_numbers <- unique(all_numbers)

output <- paste(unique_numbers, collapse = ",")
cat(output)

######################################################

# Melt matrices for plotting
df_data <- melt(matrix_data)
df_modified_1 <- melt(modified_matrix_1)
df_modified_2 <- melt(modified_matrix_2)

####################################################################
target_position_list_EXT1bs_in_EXT2H <- c(6, 9, 10, 13, 14, 17, 20, 21, 24, 53, 54, 55, 56, 57, 58, 
                                          59, 60, 62, 63, 64, 65, 66, 68, 74, 75, 76, 78, 81, 82, 
                                          83, 86)
target_position_list_EXT1bs_in_EXT2V <- c(93, 97, 99, 101, 106, 223, 224, 228, 229, 251, 
                                          252, 253, 254, 255, 256, 362, 363, 373, 375, 376, 379, 
                                          380, 381, 382, 383, 384, 385, 388, 391, 392, 395, 396, 
                                          399, 402, 403, 406, 409, 410, 436, 437, 438, 439, 440, 
                                          441, 442, 443, 446, 448, 459, 460, 461, 463, 464, 470, 
                                          471, 472, 473, 577, 580, 581, 584, 594, 612, 613, 614, 
                                          615, 616, 665, 666, 667, 668, 671, 672, 674, 718, 720, 
                                          721, 722, 723, 724, 725, 726, 727, 728, 729, 730, 731, 
                                          732, 733, 737, 738, 739, 740)

# Combine all target positions into one data frame
target_positionsV <- data.frame(
  pos = c(target_position_list_EXT1bs_in_EXT2V),
  color = c(rep("#C11C84", length(target_position_list_EXT1bs_in_EXT2V)))
)
# Combine all target positions into one data frame
target_positionsH <- data.frame(
  pos = c(target_position_list_EXT1bs_in_EXT2H),
  color = c(rep("#C11C84", length(target_position_list_EXT1bs_in_EXT2H)))
)

# Create the combined plot
combined_plot <- ggplot(mapping = aes(x = Var1, y = Var2)) +
  geom_tile(data = df_data, aes(fill = value), alpha = 1) +
  scale_fill_gradient(low = "darkgreen", high = "transparent") +
  new_scale_fill() +
  geom_tile(data = df_modified_1, aes(fill = value)) +
  scale_fill_gradient(low = "lightpink", high = "transparent") +
  scale_x_continuous(name = "", breaks = seq(min(df_data$Var1), max(df_data$Var1), by = 100), labels = seq(min(df_data$Var1), max(df_data$Var1), by = 100)) +
  # scale_y_continuous(name = "", breaks = seq(min(df_data$Var2), max(df_data$Var2), by = 100), labels = seq(min(df_data$Var2), max(df_data$Var2), by = 100)) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_blank(),
        axis.ticks.x = element_line(),
        axis.ticks.y = element_blank(),
        axis.title = element_blank(), 
        legend.position = "none")

# Add vertical and horizontal lines with adjustable lengths using geom_segment
combined_plot <- combined_plot +
  geom_segment(data = target_positionsV, aes(x = pos, xend = pos, y = 0, yend = pos, color = color),
               linetype = "solid", linewidth = 0.1, alpha = 0.5, show.legend = FALSE) +
  scale_color_identity()

# Add vertical and horizontal lines with adjustable lengths using geom_segment
combined_plot <- combined_plot +
  geom_segment(data = target_positionsH, aes(x = pos, xend = pos, y = pos, yend = 746, color = color),
               linetype = "solid", linewidth = 0.1, alpha = 0.5, show.legend = FALSE) +
  scale_color_identity()

# Save the plot
ggsave(file.path("PAE/", "AF3-lines4_BS_EXT.png"), 
       plot = combined_plot,
       width = 1000, height = 1000, units = "px", dpi = 300)

#######################################################################
####################################################################

sorted_positions <- sort(EXT1_PV)
cat(paste(sorted_positions, collapse = ", "))

EXT1_PV_V <- c(113,134,140,164,191,198,203,220,235,268,270,271,
               280,294,316,331,335,339,340,341,343,344,346,355,356,370,373,377,
               400,427,436,440,454,466,473,477,486,490,496,529,537,545,554,562,
               575,627,644,707,725,739)
EXT1_PV_V_340 <- c(340)

EXT1_PV_H <- c(2,3,39,41, 67,72)
# Combine all target positions into one data frame
target_positionsV <- data.frame(
  pos = c(EXT1_PV_V),
  color = c(rep("#E4181C", length(EXT1_PV_V)))
)
# Combine all target positions into one data frame
target_positionsH <- data.frame(
  pos = c(EXT1_PV_H),
  color = c(rep("#E4181C", length(EXT1_PV_H)))
)
# Plot PV
combined_plot <- ggplot(mapping = aes(x = Var1, y = Var2)) +
  geom_tile(data = df_data, aes(fill = value), alpha = 0.7) +
  scale_fill_gradient(low = "darkgreen", high = "transparent") +
  new_scale_fill() +
  geom_tile(data = df_modified_2, aes(fill = value)) +
  scale_fill_gradient(low = "#E4181C", high = "transparent") +
  new_scale_fill() +
  scale_x_continuous(name = "", breaks = seq(min(df_data$Var1), max(df_data$Var1), by = 100), labels = seq(min(df_data$Var1), max(df_data$Var1), by = 100)) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_blank(), 
        axis.ticks.x = element_line(),
        axis.ticks.y = element_blank(), 
        axis.title = element_blank(), 
        legend.position = "none")

# Add vertical and horizontal lines with adjustable lengths using geom_segment
combined_plot <- combined_plot +
  geom_segment(data = target_positionsV, aes(x = pos, xend = pos, y = 0, yend = pos, color = color),
               linetype = "solid", linewidth = 0.1, alpha = 0.5, show.legend = FALSE) +
  scale_color_identity()

# Add vertical and horizontal lines with adjustable lengths using geom_segment
combined_plot <- combined_plot +
  geom_segment(data = target_positionsH, aes(x = pos, xend = pos, y = pos, yend = 746, color = color),
               linetype = "solid", linewidth = 0.1, alpha = 0.5, show.legend = FALSE) +
  scale_color_identity()

# Save the plot
ggsave(file.path("PAE", "AF3-lines1_PV_EXT1.png"), 
       plot = combined_plot,
       width = 1000, height = 1000, units = "px", dpi = 300)

#
# Plot PV
combined_plot <- ggplot(mapping = aes(x = Var1, y = Var2)) +
  geom_tile(data = df_data, aes(fill = value), alpha = 0.7) +
  scale_fill_gradient(low = "darkgreen", high = "transparent") +
  new_scale_fill() +
  geom_tile(data = df_modified_5, aes(fill = value)) +
  scale_fill_gradient(low = "#E4181C", high = "transparent") +
  new_scale_fill() +
  theme_classic() +
  theme(axis.text = element_blank(), 
        axis.ticks = element_blank(), 
        axis.title = element_blank(), 
        legend.position = "none")

ggsave(file.path("PAE/", paste("AF3-PV5.png", sep = "")), 
       combined_plot,
       width = 1000, height = 1000, units = "px", dpi = 300)

