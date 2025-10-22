library(tidyverse)
library(forcats)
library(readr)
library(stringr)

go_df <- read_delim("KEGG_2021_Human_table.txt",
                    delim = "\t",
                    col_types = cols(.default = "c"),
                    trim_ws = TRUE,
                    show_col_types = FALSE)

names(go_df) <- names(go_df) %>% str_replace_all("\ufeff", "") %>% str_trim()

message("Columns detected: ", paste(names(go_df), collapse = " | "))

if(!("Combined Score" %in% names(go_df))) {
  stop("Couldn't find column 'Combined Score'. Check column names above and adjust code.")
}

go_df <- go_df %>%
  mutate(`Combined Score` = if_else(is.na(`Combined Score`), NA_character_, `Combined Score`),
         `Combined Score` = str_replace_all(`Combined Score`, ",", ""),
         `Combined Score` = parse_double(`Combined Score`, na = c("", "NA")))

go_top10 <- go_df %>%
  arrange(desc(`Combined Score`)) %>%
  slice_head(n = 10) %>%
  mutate(Term_wrap = fct_reorder(Term, `Combined Score`, .desc = FALSE))

#plot
max_cs <- max(go_top10$`Combined Score`, na.rm = TRUE)
barplot <- ggplot(go_top10, aes(x = Term_wrap, y = `Combined Score`, fill = `Combined Score`)) +
  geom_col(color = "white", size = 0.35) +
  geom_text(aes(y = 10, label = Term), 
            hjust = 0, size = 7) +
  coord_flip() +
  scale_fill_gradient(low = "green2", high = "green2") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12)), limits = c(0, max_cs * 1.12)) +
  labs(title = "KEGG 2021 Human", x = NULL, y = "Combined Score") +
  theme_minimal(base_size = 13) +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = "bold", color = "red3", size = 18),
        axis.text.y = element_blank(),
        legend.position = "none")