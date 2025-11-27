# График EXT1 с позицией 340
setwd("C:\\Users\\jlr10\\OneDrive - North-Eastern Federal University in Yakutsk\\A-IM-G(20)\\НИЛ\\2025 съезд генетиков")

library(jsonlite)
library(ggnewscale)
library(scales)
library(reshape2)
library(ggplot2)

# Загрузка данных EXT1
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

# Средняя матрица
matrix_data <- (matrix_data_0 + matrix_data_1 + matrix_data_2 + 
                  matrix_data_3 + matrix_data_4) / 5

rownames(matrix_data) <- 1:nrow(matrix_data)
colnames(matrix_data) <- 1:ncol(matrix_data)

# Создаем модифицированную матрицу только для позиции 340
modified_matrix_340 <- matrix(30, nrow = 746, ncol = 746)
target_position <- 340

# Применяем фильтр < 5 для позиции 340
closest_rows <- which(matrix_data[target_position, ] < 5)
closest_cols <- which(matrix_data[, target_position] < 5)
closest_both <- intersect(closest_rows, closest_cols)
modified_matrix_340[closest_both, closest_both] <- matrix_data[closest_both, closest_both]

#################################################### FOR PAE CONNECTION for py
# Find row and column numbers with values less than 30
rows_less_than_30 <- which(rowSums(modified_matrix_340 < 30) > 0)
cols_less_than_30 <- which(colSums(modified_matrix_340 < 30) > 0)

# Combine row and column numbers into a single vector
all_numbers <- c(rows_less_than_30, cols_less_than_30)

# Get unique numbers
unique_numbers <- unique(all_numbers)

output <- paste(unique_numbers, collapse = ",")
cat(output)

# Подготовка данных для графика
df_data <- melt(matrix_data)
df_modified_340 <- melt(modified_matrix_340)

# Создаем данные для линии позиции 340
target_position_df <- data.frame(
  pos = target_position,
  color = "#E4181C"
)

# Создаем график
plot_340 <- ggplot(mapping = aes(x = Var1, y = Var2)) +
  geom_tile(data = df_data, aes(fill = value), alpha = 0.7) +
  scale_fill_gradient(low = "darkgreen", high = "transparent") +
  new_scale_fill() +
  geom_tile(data = df_modified_340, aes(fill = value)) +
  scale_fill_gradient(low = "#E4181C", high = "transparent") +
  scale_x_continuous(name = "", breaks = seq(0, 746, by = 100), 
                     labels = seq(0, 746, by = 100)) +
  #scale_y_continuous(name = "", breaks = seq(0, 746, by = 100), 
   #                  labels = seq(0, 746, by = 100)) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_blank(),
        axis.ticks.x = element_line(),
        axis.ticks.y = element_blank(),
        axis.title = element_blank(), 
        legend.position = "none") +
  # Добавляем линии для позиции 340
  geom_segment(data = target_position_df, 
               aes(x = pos, xend = pos, y = 0, yend = pos, color = color),
               linetype = "solid", linewidth = 0.5, alpha = 0.7) +
  geom_segment(data = target_position_df,
               aes(x = pos, xend = pos, y = pos, yend = 746, color = color),
               linetype = "solid", linewidth = 0.5, alpha = 0.7) +
  scale_color_identity() # +
  # ggtitle("EXT1 - Position 340 (filter < 3)")
# Создаем фрейм для разметки доменов
domains_data <- data.frame(
  start_aa = c(1, 113, 436, 478, 728),
  end_aa   = c(112, 435, 477, 727, 746),
  domain   = c("","GlcA-T","","GlcNAc-T",""),
  color    = c("transparent","orange","transparent","#1f78b4","transparent")
)

# Добавляем разметку на график
for(i in 1:nrow(domains_data)) {
  plot_340 <- plot_340 +
    annotate("rect",
             xmin = 747, xmax = 787,
             ymin = domains_data$start_aa[i],
             ymax = domains_data$end_aa[i],
             fill = domains_data$color[i],
             alpha = 0.7) +
    annotate("text",
             x = 767,
             y = (domains_data$start_aa[i] + domains_data$end_aa[i])/2,
             label = domains_data$domain[i],
             color = ifelse(domains_data$color[i]=="transparent","black","white"),
             angle = 90,
             size = 4)
}
# Сохраняем график
ggsave(file.path("PAE/", "EXT1_position_340dayaanaday.png"), 
       plot = plot_340,
       width = 1000, height = 1000, units = "px", dpi = 300)

print("График EXT1 с позицией 340 сохранен!")


##############################################################################

# График комплекса EXT1-EXT2 с подсветкой позиции 340
setwd("C:\\Users\\jlr10\\OneDrive - North-Eastern Federal University in Yakutsk\\A-IM-G(20)\\НИЛ\\2025 съезд генетиков")

library(jsonlite)
library(ggnewscale)
library(scales)
library(reshape2)
library(ggplot2)

# Загрузка данных комплекса
data_0 <- fromJSON("prot_ext/fold_gen25_ext1ext2comp/fold_gen25_ext1ext2comp_full_data_0.json")
matrix_data_list_0 <- data_0["pae"]
matrix_data_0 <- matrix(unlist(matrix_data_list_0), nrow = 1464, ncol = 1464) # 746 + 718 = 1464

data_1 <- fromJSON("prot_ext/fold_gen25_ext1ext2comp/fold_gen25_ext1ext2comp_full_data_1.json")
matrix_data_list_1 <- data_1["pae"]
matrix_data_1 <- matrix(unlist(matrix_data_list_1), nrow = 1464, ncol = 1464)

data_2 <- fromJSON("prot_ext/fold_gen25_ext1ext2comp/fold_gen25_ext1ext2comp_full_data_2.json")
matrix_data_list_2 <- data_2["pae"]
matrix_data_2 <- matrix(unlist(matrix_data_list_2), nrow = 1464, ncol = 1464)

data_3 <- fromJSON("prot_ext/fold_gen25_ext1ext2comp/fold_gen25_ext1ext2comp_full_data_3.json")
matrix_data_list_3 <- data_3["pae"]
matrix_data_3 <- matrix(unlist(matrix_data_list_3), nrow = 1464, ncol = 1464)

data_4 <- fromJSON("prot_ext/fold_gen25_ext1ext2comp/fold_gen25_ext1ext2comp_full_data_4.json")
matrix_data_list_4 <- data_4["pae"]
matrix_data_4 <- matrix(unlist(matrix_data_list_4), nrow = 1464, ncol = 1464)

# Средняя матрица
matrix_data <- (matrix_data_0 + matrix_data_1 + matrix_data_2 + 
                  matrix_data_3 + matrix_data_4) / 5

rownames(matrix_data) <- 1:nrow(matrix_data)
colnames(matrix_data) <- 1:ncol(matrix_data)

# Создаем модифицированную матрицу для подсветки позиции 340
modified_matrix_340 <- matrix(30, nrow = 1464, ncol = 1464)
target_position <- 340  # Позиция в EXT1

# Применяем фильтр < 5 для позиции 340
closest_rows <- which(matrix_data[target_position, ] < 8)
closest_cols <- which(matrix_data[, target_position] < 8)
closest_both <- intersect(closest_rows, closest_cols)
modified_matrix_340[closest_both, closest_both] <- matrix_data[closest_both, closest_both]

#################################################### FOR PAE CONNECTION for py
# Find row and column numbers with values less than 30
rows_less_than_30 <- which(rowSums(modified_matrix_340 < 30) > 0)
cols_less_than_30 <- which(colSums(modified_matrix_340 < 30) > 0)

# Combine row and column numbers into a single vector
all_numbers <- c(rows_less_than_30, cols_less_than_30)

# Get unique numbers
unique_numbers <- unique(all_numbers)

output <- paste(unique_numbers, collapse = ",")
cat(output)


# Подготовка данных для графика
df_data <- melt(matrix_data)
df_modified_340 <- melt(modified_matrix_340)

# Создаем график комплекса
complex_plot <- ggplot(mapping = aes(x = Var1, y = Var2)) +
  # Основная PAE матрица
  geom_tile(data = df_data, aes(fill = value), alpha = 0.7) +
  scale_fill_gradient(low = "darkgreen", high = "transparent") +
  
  # Подсветка области вокруг позиции 340
  new_scale_fill() +
  geom_tile(data = df_modified_340, aes(fill = value)) +
  scale_fill_gradient(low = "#E4181C", high = "transparent") +
  
  # Настройки осей
  scale_x_continuous(name = "", 
                     breaks = c(373, 1119), # середины EXT1 и EXT2
                     labels = c("EXT1", "EXT2"),
                     expand = c(0, 0)) +
  scale_y_continuous(name = "",
                     breaks = c(373, 1119),
                     labels = c("EXT1", "EXT2"),
                     expand = c(0, 0)) +
  theme_classic() +
  theme(axis.text.x = element_text(linewidth = 12),
        axis.text.y = element_blank(),
        axis.ticks.x = element_line(),
        axis.ticks.y = element_blank(),
        axis.title = element_blank(), 
        legend.position = "none") +
  
  # Добавляем линии разделения белков
  geom_vline(xintercept = 746.5, linetype = "dashed", color = "black", size = 0.5) +
  geom_hline(yintercept = 746.5, linetype = "dashed", color = "black", size = 0.5) +
  
  # Добавляем линии для позиции 340
  geom_vline(xintercept = target_position, linetype = "solid", color = "#E4181C", size = 0.3, alpha = 0.8) +
  geom_hline(yintercept = target_position, linetype = "solid", color = "#E4181C", size = 0.3, alpha = 0.8)


# Сохраняем график
ggsave(file.path("PAE/", "EXT1_EXT2_complex_with_340day.png"), 
       plot = complex_plot,
       width = 1000, height = 1000, units = "px", dpi = 300)

print("График комплекса EXT1-EXT2 с подсветкой позиции 340 сохранен!")

####################################################################

# График EXT2 с экзонами
setwd("C:\\Users\\jlr10\\OneDrive - North-Eastern Federal University in Yakutsk\\A-IM-G(20)\\НИЛ\\2025 съезд генетиков")

library(jsonlite)
library(ggnewscale)
library(scales)
library(reshape2)
library(ggplot2)

# Загрузка данных EXT2 (используем ваш существующий код)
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

# Средняя матрица
matrix_data <- (matrix_data_0 + matrix_data_1 + matrix_data_2 + 
                  matrix_data_3 + matrix_data_4) / 5

rownames(matrix_data) <- 1:nrow(matrix_data)
colnames(matrix_data) <- 1:ncol(matrix_data)

# Данные об экзонах (в аминокислотах)
# Конвертируем нуклеотиды в аминокислоты (делим на 3)
exons_data <- data.frame(
  exon = 2:14,
  start_aa = c(1, 179, 209, 248, 314, 360, 392, 436, 499, 555, 603, 646, 673),
  end_aa = c(178, 208, 247, 313, 359, 391, 435, 498, 554, 602, 645, 672, 718),
  color = rep(c("red", "#FF0000", "#FF0000", "#FF0000", "#FF0000", 
                "#FF0000", "#FF0000", "#7f7f7f", "#7f7f7f", "#7f7f7f", "#7f7f7f"
                , "#7f7f7f", "#7f7f7f"), 
              length.out = 13)
)

# Подготовка данных для графика
df_data <- melt(matrix_data)

# Создаем основной график
exon_plot <- ggplot() +
  # PAE матрица
  geom_tile(data = df_data, aes(x = Var1, y = Var2, fill = value)) +
  scale_fill_gradient(low = "#E75480", high = "transparent") +
  
  # Настройки осей
  scale_x_continuous(name = "Amino Acid Position", 
                     breaks = seq(0, 718, by = 100),
                     expand = c(0, 0)) +
  scale_y_continuous(name = "Amino Acid Position",
                     breaks = seq(0, 718, by = 100),
                     expand = c(0, 0)) +
  
  theme_classic() +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_blank(),
        axis.ticks.x = element_line(),
        axis.ticks.y = element_blank(),
        axis.title = element_blank(), 
        legend.position = "none")

# Создаем фрейм для разметки доменов
domains_data <- data.frame(
  start_aa = c(1, 103, 420, 454, 700),
  end_aa   = c(102, 419, 453, 699, 718),
  domain   = c("","GlcA-T","","GlcNAc-T",""),
  color    = c("transparent","orange","transparent","#1f78b4","transparent")
)

# Добавляем разметку на график
for(i in 1:nrow(domains_data)) {
  exon_plot <- exon_plot +
    annotate("rect",
             xmin = 719, xmax = 759,
             ymin = domains_data$start_aa[i],
             ymax = domains_data$end_aa[i],
             fill = domains_data$color[i],
             alpha = 0.7) +
    annotate("text",
             x = 739,
             y = (domains_data$start_aa[i] + domains_data$end_aa[i])/2,
             label = domains_data$domain[i],
             color = ifelse(domains_data$color[i]=="transparent","black","white"),
             angle = 90,
             size = 4)
}

# Добавляем разметку экзонов на оси Y
for(i in 1:nrow(exons_data)) {
  exon_plot <- exon_plot +
    # Левая ось - экзоны
    annotate("rect", 
             xmin = exons_data$start_aa[i], 
             xmax = exons_data$end_aa[i],
             ymin = 718, ymax = 750,
             fill = exons_data$color[i],
             alpha = 0.7) +
    annotate("text",
             x = (exons_data$start_aa[i] + exons_data$end_aa[i]) / 2,
             y = 734,
             label = exons_data$exon[i],
             size = 4,
             color = "white",
             angle = 0)
}

# Легенда экзонов
#exon_legend <- ggplot(exons_data) +
  #geom_rect(aes(xmin = exon - 0.4, xmax = exon + 0.4, 
  #              ymin = 0, ymax = 1, fill = color)) +
  #geom_text(aes(x = exon, y = 0.5, label = exon), size = 4, color = "white") +
  #scale_fill_identity() +
  #theme_void() +
  #theme(plot.margin = margin(0, 0, 0, 0))
# Добавляем вертикальные и горизонтальные линии на позиции 104 и 251
exon_plot <- exon_plot +
  geom_hline(yintercept = 104, color = "black", size = 0.6, linetype = "dashed") +
  geom_hline(yintercept = 251, color = "black", size = 0.6, linetype = "dashed")
# Сохраняем основной график
ggsave(file.path("PAE/", "EXT2_with_exonsdayaanaday.png"), 
       plot = exon_plot,
       width = 1000, height = 1000, units = "px", dpi = 300)

# Сохраняем легенду отдельно
#ggsave(file.path("PAE/", "EXT2_exons_legend.png"), 
 #      plot = exon_legend,
 #      width = 800, height = 200, units = "px", dpi = 300)

print("График EXT2 с экзонами сохранен!")


#

