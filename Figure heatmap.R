library(tidyverse)

setwd("C:\\Users\\jlr10\\OneDrive - North-Eastern Federal University in Yakutsk\\A-IM-G(20)\\НИЛ\\2025 статья Александры\\ARTICLE")

# читаем CSV
df <- read.table("Variant_Exostoses_local.csv",
                 sep = ";",
                 header = TRUE,
                 check.names = FALSE,
                 stringsAsFactors = FALSE)

# сортировка по Order
df <- df %>% arrange(Order)

# Localization как фактор с уровнем по порядку
df$Localization <- factor(df$Localization, levels = rev(df$Localization))

# перевод значений в проценты
df_percent <- df
df_percent[ , 3:ncol(df_percent)] <- df_percent[ , 3:ncol(df_percent)] * 100

# long-формат
df_long <- df_percent %>%
  pivot_longer(
    cols = 3:ncol(df_percent),
    names_to = "Variant",
    values_to = "Value"
  )

# тепловая карта
p <- ggplot(df_long, aes(x = Variant, y = Localization, fill = Value)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "orange") +
  theme_minimal(base_size = 20) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    panel.grid = element_blank()
  ) +
  labs(fill = "%", x = "Variant", y = "Localization")

# сохранение JPEG 2000x2000 px, 300 dpi
ggsave(
  "heatmap_ordered.jpeg",
  plot = p,
  width = 2000/300,
  height = 2000/300,
  dpi = 300,
  units = "in"
)

################################################################################

library(ggplot2)

df <- data.frame(
  Severity = c("Moderate", "Severe"),
  Count = c(40, 45)
)

p <- ggplot(df, aes(x = "", y = Count, fill = Severity)) +
  geom_col(width = 1, color = "white") +
  geom_text(aes(label = Count),
            position = position_stack(vjust = 0.5),
            size = 5) +
  coord_polar("y") +
  theme_void() +
  ggtitle("MHE groups") +
  scale_fill_brewer(palette = "Set2") +
  theme(
    plot.title = element_text(hjust = 0.5)  # центрирование заголовка
  )


# сохранить файл 1000×1000, 300 dpi
ggsave("severity_pie.jpeg", p,
       width = 1000/300, height = 1000/300, dpi = 300)


############################################################################


library(ggplot2)
library(ggrepel)
library(dplyr)

df <- data.frame(
  Ethnicity = c("Yakut", "Russian", "Even", "Tatar", "Ukrainian"),
  Count = c(70, 8, 5, 1, 1)
)

df <- df %>%
  arrange(desc(Ethnicity)) %>%
  mutate(
    fraction = Count / sum(Count),
    ymax = cumsum(fraction),
    ymin = c(0, head(ymax, n = -1)),
    label_position = (ymax + ymin) / 2
  )

p <- ggplot(df, aes(ymax = ymax, ymin = ymin, xmax = 1, xmin = 0, fill = Ethnicity)) +
  geom_rect(color = "white") +
  coord_polar(theta = "y") +
  geom_label_repel(
    aes(
      x = 1.2,
      y = label_position,
      label = Count
    ),
    show.legend = FALSE,
    size = 5,
    direction = "y",
    force = 5,
    nudge_x = 0
  ) +
  theme_void() +
  ggtitle("Study cohort") +
  scale_fill_brewer(palette = "Set2") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave("ethnicity_pie.jpeg", p, width = 1000/300, height = 1000/300, dpi = 300)

################################################################################

library(ggplot2)

df <- data.frame(
  Sample = c("DNA unavailable", "DNA available"),
  Count = c(28, 57)
)

p <- ggplot(df, aes(x = "", y = Count, fill = Sample)) +
  geom_col(width = 1, color = "white") +
  geom_text(aes(label = Count),
            position = position_stack(vjust = 0.5),
            size = 5) +
  coord_polar("y") +
  theme_void() +
  ggtitle("Genetic screening") +
  scale_fill_brewer(palette = "Set2") +
  theme(
    plot.title = element_text(hjust = 0.5)  # центрирование заголовка
  )


# сохранить файл 1000×1000, 300 dpi
ggsave("DNA_pie.jpeg", p,
       width = 1000/300, height = 1000/300, dpi = 300)

################################################################################

library(ggplot2)

df <- data.frame(
  Variants = c("EXT1", "EXT2", "EXT1 novel"),
  Count = c(5, 2, 3)
)

custom_colors <- c(
  "EXT1" = "#66c2a5",
  "EXT2" = "#fc8d62",
  "EXT1 novel" = "gold"
)

p <- ggplot(df, aes(x = "", y = Count, fill = Variants)) +
  geom_col(width = 1, color = "white") +
  geom_text(aes(label = Count),
            position = position_stack(vjust = 0.5),
            size = 5) +
  coord_polar("y") +
  theme_void() +
  ggtitle("MHE cause") +
  scale_fill_manual(values = custom_colors) +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

ggsave("variants_pie.jpeg", p,
       width = 1000/300, height = 1000/300, dpi = 300)

################################################################################

library(ggplot2)

df <- data.frame(
  Validated = c("EXT1", "EXT2", "Unknown"),
  Count = c(13, 35, 9)
)

p <- ggplot(df, aes(x = "", y = Count, fill = Validated)) +
  geom_col(width = 1, color = "white") +
  geom_text(aes(label = Count),
            position = position_stack(vjust = 0.5),
            size = 5) +
  coord_polar("y") +
  theme_void() +
  ggtitle("MHE cohort variants") +
  scale_fill_brewer(palette = "Set2") +
  theme(
    plot.title = element_text(hjust = 0.5)  # центрирование заголовка
  )


# сохранить файл 1000×1000, 300 dpi
ggsave("patientsDNA_pie.jpeg", p,
       width = 1000/300, height = 1000/300, dpi = 300)

################################################################################
library(ggplot2)
library(reshape2)

# данные
m <- matrix(c(
  0.022222222, 0.777777778, 1.688888889, 2.466666667,
  0.45,         0.75,        1.375,       2.575
), nrow = 2, byrow = TRUE)

df <- melt(m)
colnames(df) <- c("Row", "Col", "Value")

# максимальное значение для нормировки цвета
max_val <- max(df$Value)

p <- ggplot(df, aes(x = Col, y = Row, fill = Value)) +
  geom_tile(color = "grey80") +
  geom_text(aes(label = round(Value, 3)), size = 5) +
  scale_fill_gradient(
    low = "white",
    high = "red",
    limits = c(0, max_val)
  ) +
  scale_y_reverse() +   # чтобы не переворачивало порядок
  theme_minimal(base_size = 14) +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    panel.grid = element_blank()
  )

# сохранить 1000×1000, 300 dpi
ggsave("heatmap_red.jpeg", p,
       width = 1000/300, height = 1000/300, dpi = 300)
