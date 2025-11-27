setwd("C:\\Users\\jlr10\\OneDrive - North-Eastern Federal University in Yakutsk\\A-IM-G(20)\\НИЛ\\2025 съезд генетиков")

library(jsonlite)
library(ggnewscale)
library(scales)
library(reshape2)
library(ggplot2)

data_0 <- fromJSON("prot_ext/fold_gen25_ext2/fold_gen25_ext2_full_data_0.json")
matrix_data_list_0 <- data_0["pae"]
matrix_data_0 <- matrix(unlist(matrix_data_list_0), nrow = 718, ncol = 718)

data_1 <- fromJSON("prot_ext/fold_gen25_ext2/fold_gen25_ext2_full_data_1.json")
matrix_data_list_1 <- data_1["pae"]
matrix_data_1 <- matrix(unlist(matrix_data_list_1), nrow = 718, ncol = 718)

data_2 <- fromJSON("prot_ext/fold_gen25_ext2/fold_gen25_ext2_full_data_2.json")
matrix_data_list_2 <- data_2["pae"]
matrix_data_2 <- matrix(unlist(matrix_data_list_2), nrow = 718, ncol = 718)

data_3 <- fromJSON("prot_ext/fold_gen25_ext2/fold_gen25_ext2_full_data_3.json")
matrix_data_list_3 <- data_3["pae"]
matrix_data_3 <- matrix(unlist(matrix_data_list_3), nrow = 718, ncol = 718)

data_4 <- fromJSON("prot_ext/fold_gen25_ext2/fold_gen25_ext2_full_data_4.json")
matrix_data_list_4 <- data_4["pae"]
matrix_data_4 <- matrix(unlist(matrix_data_list_4), nrow = 718, ncol = 718)

###
# mean
matrix_data <- (matrix_data_0 + matrix_data_1 + matrix_data_2 + 
                  matrix_data_3 + matrix_data_4) / 5

###

rownames(matrix_data) <- 1:nrow(matrix_data)
colnames(matrix_data) <- 1:ncol(matrix_data)

EXT2_in_for_EXT1 <- c(25, 28, 29, 32, 33, 35, 36, 39, 40, 43, 60, 61, 62, 63, 
                      84, 86, 88, 93, 94, 98, 108, 111, 125, 126, 127, 128, 
                      129, 130, 131, 134, 135, 137, 138, 143, 145, 158, 160,
                      161, 191, 192, 219, 220, 224, 225, 233, 235, 260, 262,
                      264, 265, 296, 324, 346, 347, 357, 359, 360, 363, 364, 
                      365, 366, 367, 368, 376, 379, 380, 381, 383, 384, 387, 
                      416, 420, 421, 423, 425, 426, 435, 438, 439, 440, 442, 
                      443, 444, 445, 446, 447, 448, 449, 450, 451, 454, 532, 
                      551, 554, 555, 558, 560, 586, 587, 588, 589, 590, 601, 
                      602, 603, 606, 640, 642, 645, 648, 650, 692, 693, 694, 
                      695, 696, 697, 698, 699, 700, 701, 702, 703, 705, 710, 
                      711, 717, 718)
EXT2_PV <- c(128, 257, 3, 4, 133, 135, 392, 393, 142, 639, 530, 150, 152, 412,
             287, 288, 417, 166, 42, 170, 299, 429, 174, 561, 179, 180, 307, 
             310, 569, 188, 576, 202, 587, 78, 335, 339, 212, 85, 341, 87, 471,
             95, 223, 351, 227, 358, 360, 363, 237, 370, 250, 380, 255)

############################

modified_matrix_1 <- matrix(30, nrow = 718, ncol = 718)
modified_matrix_2 <- matrix(30, nrow = 718, ncol = 718)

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

modified_matrix_1 <- modify_matrix(matrix_data, EXT2_in_for_EXT1, modified_matrix_1)
modified_matrix_2 <- modify_matrix_pv(matrix_data, EXT2_PV, modified_matrix_2)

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
target_position_list_EXT2bs_in_EXT1H <- c(25, 28, 29, 32, 33, 35, 36, 39, 40, 43)
target_position_list_EXT2bs_in_EXT1V <- c(60, 61, 62, 63, 
                                          84, 86, 88, 93, 94, 98, 108, 111, 125, 126, 127, 128, 
                                          129, 130, 131, 134, 135, 137, 138, 143, 145, 158, 160,
                                          161, 191, 192, 219, 220, 224, 225, 233, 235, 260, 262,
                                          264, 265, 296, 324, 346, 347, 357, 359, 360, 363, 364, 
                                          365, 366, 367, 368, 376, 379, 380, 381, 383, 384, 387, 
                                          416, 420, 421, 423, 425, 426, 435, 438, 439, 440, 442, 
                                          443, 444, 445, 446, 447, 448, 449, 450, 451, 454, 532, 
                                          551, 554, 555, 558, 560, 586, 587, 588, 589, 590, 601, 
                                          602, 603, 606, 640, 642, 645, 648, 650, 692, 693, 694, 
                                          695, 696, 697, 698, 699, 700, 701, 702, 703, 705, 710, 
                                          711, 717, 718)

# Combine all target positions into one data frame
target_positionsV <- data.frame(
  pos = c(target_position_list_EXT2bs_in_EXT1V),
  color = c(rep("darkgreen", length(target_position_list_EXT2bs_in_EXT1V)))
)
# Combine all target positions into one data frame
target_positionsH <- data.frame(
  pos = c(target_position_list_EXT2bs_in_EXT1H),
  color = c(rep("darkgreen", length(target_position_list_EXT2bs_in_EXT1H)))
)

# Create the combined plot
combined_plot <- ggplot(mapping = aes(x = Var1, y = Var2)) +
  geom_tile(data = df_data, aes(fill = value), alpha = 1) +
  scale_fill_gradient(low = "#C11C84", high = "transparent") +
  new_scale_fill() +
  geom_tile(data = df_modified_1, aes(fill = value)) +
  scale_fill_gradient(low = "palegreen", high = "transparent") +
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
  geom_segment(data = target_positionsH, aes(x = pos, xend = pos, y = pos, yend = 718, color = color),
               linetype = "solid", linewidth = 0.1, alpha = 0.5, show.legend = FALSE) +
  scale_color_identity()

# Save the plot
ggsave(file.path("PAE/", "AF3-lines3llg_BS_EXT2.png"), 
       plot = combined_plot,
       width = 1000, height = 1000, units = "px", dpi = 300)

#######################################################################
####################################################################

sorted_positions <- sort(EXT2_PV)
cat(paste(sorted_positions, collapse = ", "))

EXT2_PV_V <- c(78, 85, 87, 95, 128, 133, 135, 142, 150, 152, 166, 
               170, 174, 179, 180, 188, 202, 212, 223, 227, 237, 250, 255, 
               257, 287, 288, 299, 307, 310, 335, 339, 341, 351, 358, 360, 
               363, 370, 380, 392, 393, 412, 417, 429, 471, 530, 561, 569, 
               576, 587, 639)

EXT2_PV_H <- c(3, 4, 42)
# Combine all target positions into one data frame
target_positionsV <- data.frame(
  pos = c(EXT2_PV_V),
  color = c(rep("#E4181C", length(EXT2_PV_V)))
)
# Combine all target positions into one data frame
target_positionsH <- data.frame(
  pos = c(EXT2_PV_H),
  color = c(rep("#E4181C", length(EXT2_PV_H)))
)
# Plot PV
combined_plot <- ggplot(mapping = aes(x = Var1, y = Var2)) +
  geom_tile(data = df_data, aes(fill = value), alpha = 1) +
  scale_fill_gradient(low = "lightpink", high = "transparent") +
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
ggsave(file.path("PAE", "AF3-linesEXT2_PV.png"), 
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

