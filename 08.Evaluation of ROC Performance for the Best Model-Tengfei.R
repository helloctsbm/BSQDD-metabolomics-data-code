library(pROC)
library(dplyr)

outDir   <- "D:/R/metabonomics-TCMtreat/05LASSO/ML_Results"
perfFile <- file.path(outDir, "Model_Performance_10fold.csv")

if (!file.exists(perfFile)) stop("未找到性能文件：", perfFile)

# 1) 
perf <- read.csv(perfFile, stringsAsFactors = FALSE, check.names = FALSE) %>%
  arrange(desc(AUC))

best_model <- perf$Model[1]
best_auc_csv <- perf$AUC[1]
cat("最佳模型：", best_model, "（性能表AUC=", best_auc_csv, "）\n")

# LightGBM
if (best_model == "LightGBM") {
  stop("最佳模型是 LightGBM，但原流程未保存 LightGBM 的 rds/OOF预测。请先保存 preds/y 再画ROC。")
}

# 2) 
rdsFile <- file.path(outDir, paste0("Model_", best_model, ".rds"))
if (!file.exists(rdsFile)) stop("未找到最佳模型rds：", rdsFile)

fit <- readRDS(rdsFile)

# 3) 
pred <- fit$pred
if (is.null(pred) || nrow(pred) == 0) stop("fit$pred 为空，请确认训练时 savePredictions='final'。")

if ("rowIndex" %in% colnames(pred)) {
  pred <- pred %>% arrange(rowIndex) %>% distinct(rowIndex, .keep_all = TRUE)
}

if (!("Treat" %in% colnames(pred))) {
  stop("fit$pred 中没有 Treat 概率列。实际列：", paste(colnames(pred), collapse = ", "))
}

# 4) 
y01 <- ifelse(pred$obs == "Treat", 1, 0)
score <- as.numeric(pred$Treat)

# 5) ROC + AUC + 95%CI（bootstrap）
roc1 <- roc(y01, score, quiet = TRUE)
ci1  <- ci.auc(roc1, method = "bootstrap")
ciVec <- as.numeric(ci1)

# 6) PDF
pdf(file = file.path(outDir, paste0("ROC_", best_model, "_10fold.pdf")),
    width = 5, height = 4.75)

plot(roc1,
     print.auc = TRUE,
     col = "#2E86AB",
     legacy.axes = TRUE,
     main = paste0(best_model, " (10-fold OOF ROC)"))

text(0.39, 0.43,
     paste0("95% CI: ",
            sprintf("%.03f", ciVec[1]), "-",
            sprintf("%.03f", ciVec[3])),
     col = "#2E86AB")

dev.off()

cat("完成：", file.path(outDir, paste0("ROC_", best_model, "_10fold.pdf")), "\n")
cat("AUC(recomputed)=", sprintf("%.4f", as.numeric(auc(roc1))),
    " ; 95%CI=", sprintf("%.4f", ciVec[1]), "-",
    sprintf("%.4f", ciVec[3]), "\n")
