library(tidyverse)
library(limma)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(caret)
library(randomForest)

#hàm nipals dùng để xử lý một vài giá trị na trong pca
nipals_pca <- function(X, ncomp = 2, tol = 1e-6, maxiter = 500, scale = TRUE, center = TRUE) {
  if (center) X <- sweep(X, 2, colMeans(X, na.rm = TRUE), "-")
  if (scale)  X <- sweep(X, 2, apply(X, 2, sd, na.rm = TRUE), "/")
  
  n <- nrow(X)
  p <- ncol(X)
  Tscore <- matrix(NA, n, ncomp)
  Pload  <- matrix(NA, p, ncomp)
  eigvar <- numeric(ncomp)
  
  Xres <- X
  for (h in 1:ncomp) {
    #chọn ra cột với ít giá trị na nhất
    col_idx <- which.min(colSums(is.na(Xres)))
    t_h <- Xres[, col_idx]
    t_h[is.na(t_h)] <- mean(t_h, na.rm = TRUE)
    
    for (it in 1:maxiter) {
      #tính giá trị w_h và không để ý đến na
      w_num <- colSums(Xres * t_h, na.rm = TRUE)
      w_den <- colSums(!is.na(Xres) * matrix(t_h^2, nrow = n, ncol = p))
      w_h <- w_num / w_den
      w_h <- w_h / sqrt(sum(w_h^2, na.rm = TRUE))
      
      #tính lại t_h
      t_new <- rowSums(sweep(Xres, 2, w_h, "*"), na.rm = TRUE) / sum(w_h^2)
      if (sum((t_new - t_h)^2, na.rm = TRUE) < tol) break
      t_h <- t_new
    }
    
    p_h <- colSums(Xres * t_h, na.rm = TRUE) / sum(t_h^2, na.rm = TRUE)
    Xres <- Xres - outer(t_h, p_h)
    
    Tscore[, h] <- t_h
    Pload[, h]  <- p_h
    eigvar[h]   <- var(t_h, na.rm = TRUE)
  }
  
  list(scores = Tscore, loadings = Pload, eigvar = eigvar)
}

data_file <- "matrandalog2.csv"
df <- read_csv(data_file)

log2fc_col <- names(df)[ncol(df)-1]
pval_col <- names(df)[ncol(df)]
sample_col <- names(df)[!(names(df) %in% c(log2fc_col, pval_col))]
sample_col <- sample_col[str_detect(sample_col, "KM|UT|km|ut")]

exprMat <- df[, sample_col]
exprMat <- mutate_all(exprMat, as.numeric)

label <- ifelse(str_detect(sample_col, "UT|ut"), "UT", "KM")

#PCA
expr_t <- t(exprMat)
colnames(expr_t) <- rownames(exprMat)
nipals_res <- nipals_pca(expr_t, ncomp = 2, scale = TRUE)

var_exp <- 100 * nipals_res$eigvar / sum(nipals_res$eigvar)

pca_df <- data.frame(
  PC1 = nipals_res$scores[, 1],
  PC2 = nipals_res$scores[, 2],
  label = label,
  sample = sample_col
)

pca_plot <- ggplot(pca_df, aes(PC1, PC2, color = label, label = sample)) +
  geom_point(size = 4) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCA",
    x = sprintf("PC1 (%.1f%%)", var_exp[1]),
    y = sprintf("PC2 (%.1f%%)", var_exp[2])
  ) +
  theme_classic() +
  scale_color_manual(values = c("KM" = "green4", "UT" = "orange3"))

ggsave("pca_plot.png", plot = pca_plot, width = 9, height = 6, dpi = 300)

#volcano
df$significance <- case_when(
  df[[log2fc_col]] > 1 & df[[pval_col]] < 0.05 ~ "Tăng",
  df[[log2fc_col]] < -1 & df[[pval_col]] < 0.05 ~ "Giảm",
  TRUE ~ "Không quan trọng"
)
No_increase <- sum(df$significance == "Tăng")
No_decrease <- sum(df$significance == "Giảm")
df$negLogP <- -log10(df[[pval_col]])

volcano_plot <- ggplot(df, aes(x = !!sym(log2fc_col), y = negLogP, color = significance)) +
  geom_point(alpha = 0.7, size = 2) +
  scale_color_manual(
    values = c(
      "Tăng" = "red",
      "Giảm" = "blue",
      "Không quan trọng" = "grey70"
    )
  ) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  labs(
    title = "Biểu đồ Volcano",
    x = expression(log[2]("Fold Change")),
    y = expression(-log[10]("p-value"))
  ) +
  theme_classic() +
  theme(legend.title = element_blank())

ggsave("volcano_plot.png", plot = volcano_plot, width = 6, height = 5, dpi = 300)

#heatmap
sig_df <- df %>%
  filter(!!sym(pval_col) < 0.05 & abs(!!sym(log2fc_col)) > 1)


expr_heat <- sig_df[, sample_col] %>%
  mutate_all(as.numeric) %>%
  as.matrix()

expr_heat <- t(scale(t(expr_heat)))
name=make.unique(as.character(sig_df$Gene))
rownames(expr_heat)=name


ann_col <- data.frame(Group = ifelse(str_detect(sample_col, "UT|ut"), "UT", "KM"))
rownames(ann_col) <- sample_col

ann_colors <- list(Group = c(KM = "green4", UT = "purple3"))

pheatmap(
  expr_heat,
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  show_rownames = TRUE,
  cluster_cols = TRUE,
  cluster_rows = TRUE,
  scale = "none",
  color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
  main = "Heatmap (|log2FC| > 1, p < 0.05)"
)


#heatmap theo mẫu anh Hùng
library(ComplexHeatmap)
library(circlize)
library(dendextend)

group=c(rep("KM",each=8),rep("UT",each =9))
ha=HeatmapAnnotation(condition=group,
                     col=list(condition=c("KM"="green4","UT"="orange3")),
                     annotation_name_side = "left",
                     show_legend = F)
col_fun <- colorRamp2(c(-4, -1.5, 0, 1.5, 4), c("blue4", "blue3", "white", "red3", "red4"))

column_dend <- as.dendrogram(hclust(dist(t(expr_heat))))
column_dend <- color_branches(column_dend, k = 2, col = c("green4", "orange3"))
column_dend <- set(column_dend, "branches_lwd", 2.5)

name_colors <- ifelse(group == "KM", "green4", "orange3")

hm=Heatmap(expr_heat,
           top_annotation = ha,
           show_row_names=T, name="z-score",
           show_column_names = T,
           column_split = 2,
           na_col = "black",
           cluster_columns =  column_dend,
           cluster_rows=T,
           show_column_dend = T,
           show_row_dend = T,
           border=T,
           col = col_fun,
           
           column_names_gp = grid::gpar(fontsize = 10, col = name_colors),
           row_names_gp = grid::gpar(fontsize=8))