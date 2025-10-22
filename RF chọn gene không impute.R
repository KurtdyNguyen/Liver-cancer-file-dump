library(tidyverse)
library(limma)
library(caret)
library(randomForest)

data_file <- "matrandalog2.csv"
df <- read_csv(data_file)

log2fc_col <- names(df)[ncol(df)-1]
pval_col <- names(df)[ncol(df)]
sample_col <- names(df)[!(names(df) %in% c(log2fc_col, pval_col))]
sample_col <- sample_col[str_detect(sample_col, "KM|UT|km|ut")]

# lọc biomarker
selected_genes <- c("FN1", "VWF", "IGFALS", "HSPG2", "ITIH1")

filtered_df <- df %>%
  filter(Gene %in% selected_genes)

cat("Chọn ra", nrow(filtered_df), "gene để xây dựng mô hình\n")

exprMat <- filtered_df[, sample_col]
exprMat <- mutate_all(exprMat, as.numeric)
rownames(exprMat) <- filtered_df$Gene  # safe for now since not using tibble

label <- ifelse(str_detect(sample_col, "UT|ut"), "UT", "KM")

# Không dùng NIPALS — bỏ gene có giá trị NA
exprMat_clean <- exprMat %>%
  filter(if_all(everything(), ~ !is.na(.)))

cat("Loại bỏ", nrow(exprMat) - nrow(exprMat_clean), "gene có giá trị NA\n")

# transpose
expr_t <- as.data.frame(t(exprMat_clean))
colnames(expr_t) <- rownames(exprMat_clean)
expr_t$Group <- factor(label)
colnames(expr_t) <- make.names(colnames(expr_t), unique = TRUE)

# ---- Random forest ----
set.seed(92)

ctrl <- trainControl(
  method = "repeatedcv",
  number = 5,
  repeats = 10,
  classProbs = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final"
)

rf_cv <- train(
  Group ~ .,
  data = expr_t,
  method = "rf",
  metric = "ROC",
  trControl = ctrl,
  tuneLength = 5,
  importance = TRUE
)

# shuffled control
set.seed(92)
expr_t_shuffled <- expr_t
expr_t_shuffled$Group <- sample(expr_t$Group)

rf_shuffle <- train(
  Group ~ .,
  data = expr_t_shuffled,
  method = "rf",
  metric = "ROC",
  trControl = ctrl,
  tuneLength = 5,
  importance = TRUE
)

cat("\nTrung bình ROC (xếp mẫu ngẫu nhiên):", mean(rf_shuffle$results$ROC, na.rm = TRUE), "\n")

print(rf_cv)
plot(rf_cv)

var_imp <- varImp(rf_cv)$importance %>%
  tibble::rownames_to_column("Gene")

# chọn cột dùng để xếp hạng
if ("Overall" %in% colnames(var_imp)) {
  var_imp <- var_imp %>% arrange(desc(Overall))
} else if ("MeanDecreaseGini" %in% colnames(var_imp)) {
  var_imp <- var_imp %>% arrange(desc(MeanDecreaseGini))
} else {
  num_cols <- sapply(var_imp, is.numeric)
  top_col <- names(var_imp)[which.max(colMeans(var_imp[, num_cols], na.rm = TRUE))]
  var_imp <- var_imp %>% arrange(desc(!!sym(top_col)))
}

write_csv(var_imp, "random_forest_selected_importance_complete_removal.csv")
cat("\nTrung bình ROC (10x10 CV):", mean(rf_cv$results$ROC), "\n")