library(tidyverse)
library(limma)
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

#lọc biombiomarker
selected_genes <- c("FN1", "VWF", "IGFALS", "HSPG2", "ITIH1")

filtered_df <- df %>%
  filter(Gene %in% selected_genes)

cat("Chọn ra", nrow(filtered_df), "gene để xây dựng mô hình\n")

exprMat <- filtered_df[, sample_col]
exprMat <- mutate_all(exprMat, as.numeric)

label <- ifelse(str_detect(sample_col, "UT|ut"), "UT", "KM")

#impute bằng nipals
expr_tnipals <- t(exprMat)
nipals_res <- nipals_pca(expr_tnipals, ncomp = 2, scale = TRUE)

X_reconstructed <- nipals_res$scores %*% t(nipals_res$loadings)
rownames(X_reconstructed) <- rownames(expr_tnipals)
colnames(X_reconstructed) <- colnames(expr_tnipals)

exprMat_nipals <- as.data.frame(t(X_reconstructed))

expr_t <- as.data.frame(t(exprMat_nipals))
colnames(expr_t) <- filtered_df$Gene %||% rownames(filtered_df)
expr_t$Group <- factor(label)
#sửa tên gene(R nhầm dấu "-" thành dấu trừ)
colnames(expr_t) <- make.names(colnames(expr_t))

#vào mô hình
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

  #quyết định giá trị dùng để đánh giá mô hình
  if ("Overall" %in% colnames(var_imp)) {
    var_imp <- var_imp %>% arrange(desc(Overall))
  } else if ("MeanDecreaseGini" %in% colnames(var_imp)) {
    var_imp <- var_imp %>% arrange(desc(MeanDecreaseGini))
  } else {
    num_cols <- sapply(var_imp, is.numeric)
    top_col <- names(var_imp)[which.max(colMeans(var_imp[, num_cols], na.rm = TRUE))]
    var_imp <- var_imp %>% arrange(desc(!!sym(top_col)))
  }

write_csv(var_imp, "random_forest_selected_importance_nipals.csv")
cat("\nTrung bình ROC (10x10 CV):", mean(rf_cv$results$ROC), "\n")