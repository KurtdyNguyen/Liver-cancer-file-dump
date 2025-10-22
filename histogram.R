library(tidyverse)
library(ggplot2)

df <- read_tsv("report.pg_matrix.tsv")

expr_df <- df[, 5:ncol(df)]

expr_df <- expr_df %>%
  mutate(across(everything(), ~ suppressWarnings(as.numeric(str_replace_all(., ",", ".")))))

total_genes <- nrow(expr_df)

available_genes <- colSums(!is.na(expr_df))

gene_counts <- tibble(
  Sample = c("Tổng", names(available_genes)),
  Count = c(total_genes, available_genes),
  Type = c("Tổng", rep("Available", length(available_genes)))
)

sample_order <- c("Tổng",
                  sort(names(available_genes)[grepl("^KM", names(available_genes))]),
                  sort(names(available_genes)[grepl("^UT", names(available_genes))]))
gene_counts$Sample <- factor(gene_counts$Sample, levels = sample_order)
gene_counts <- gene_counts %>%
  mutate(Color = case_when(
    Sample == "Tổng" ~ "gray40",
    str_starts(Sample, "KM") ~ "green4",
    str_starts(Sample, "UT") ~ "orange3"
  ))

hist_plot <- ggplot(gene_counts, aes(x = Sample, y = Count, fill = Color)) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_text(aes(label = Count), vjust = -0.3, size = 3.5) +
  scale_fill_identity() +
  labs(x = NULL, y = "Số lượng gene") +
  theme_minimal(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        plot.title = element_blank()
        )
