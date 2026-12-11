library(glmnet)
library(reshape2)
library(ggplot2)
library(ggrepel)

set.seed(123)

expFile  <- "Metabo.normalize.txt"  
diffFile <- "hub-module.txt"     


# =========================
read_idheader_matrix <- function(file){
  x <- read.table(file,
                  header = FALSE, sep = "\t", check.names = FALSE,
                  quote = "", comment.char = "", stringsAsFactors = FALSE)
  
  colnames(x) <- as.character(unlist(x[1, ])) 
  x <- x[-1, , drop = FALSE]
  
  rownames(x) <- make.unique(as.character(x[, 1]))  
  x <- x[, -1, drop = FALSE]
  
  x <- as.matrix(x)
  storage.mode(x) <- "numeric"
  return(x)
}

# =========================
# 1) 
# =========================
mat <- read_idheader_matrix(expFile)
#mat <- avereps(mat) 

# =========================
# 2) 
# =========================
diffTab <- read_idheader_matrix(diffFile)
diffMet <- rownames(diffTab)

diffMet <- intersect(diffMet, rownames(mat))
if(length(diffMet) < 2){
  stop("diff 代谢物与 normalize 矩阵交集过少（<2）。")
}

mat2 <- mat[diffMet, , drop = FALSE]

# =========================
# 3)  A1_Control / B1_Treat
# =========================
x <- t(mat2)  


grp <- sub("^.*_", "", rownames(x))      # Control/Treat/Diease
grp <- ifelse(grp %in% c("Disease","Disease"), "Treat", grp)

# glmnet(binomial) 
y <- ifelse(grp == "Treat", 1, 0)

keep_feat <- colSums(is.na(x)) == 0
x <- x[, keep_feat, drop = FALSE]

keep_var <- apply(x, 2, var) > 0
x <- x[, keep_var, drop = FALSE]

# =========================
# 4) LASSO logistic + 10-fold CV  
# =========================
fit <- glmnet(as.matrix(x), y, family = "binomial", alpha = 1)

cvfit <- cv.glmnet(as.matrix(x), y,
                   family = "binomial", alpha = 1,
                   type.measure = "deviance",
                   nfolds = 10)
                  
pdf(file = "cvfit.pdf", width = 6, height = 5.5)
plot(cvfit, las = 1)
dev.off()

coef_min <- coef(fit, s = cvfit$lambda.min)
idx <- which(coef_min != 0)
lassoMet <- rownames(coef_min)[idx]
lassoMet <- lassoMet[lassoMet != "(Intercept)"]
write.table(data.frame(lassoMet),
            file = "LASSO.metabolite.txt",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

# =========================
# 5) 
# =========================
colors <- c('#F39B7F', '#8491B4', '#91D1C2', '#DC0000', '#7E6148', '#B09C85',
            '#3B4992', '#008B45', '#631879', '#008280', '#5F559B', '#A20056',
            '#BC3C29', '#0072B5', '#E18727', '#AD494A', '#20854E', '#7876B1',
            '#6F99AD', '#FFDC91', '#EE4C97', '#00468B', '#42B540', '#0099B4',
            '#925E9F', '#FDAF91', '#D6616B', '#AD002A', '#ADB6B6', '#374E55',
            '#DF8F44', '#00A1D5', '#B24745', '#79AF97', '#6A6599', '#80796B',
            '#EFC000', '#E7969C', '#868686', '#CD534C', '#7AA6DC', '#003C67',
            '#8F7700', '#3B3B3B', '#A73030', '#4A6990', '#FF9900', '#FFCC00', '#756BB1')

# p × length(lambda)
beta_mat <- as.matrix(fit$beta)
melt.data <- melt(data.frame(x = log(fit$lambda), t(beta_mat)), id = "x")

textdata <- lapply(as.character(unique(melt.data$variable)), function(v){
  di <- melt.data[melt.data$variable == v, , drop = FALSE]
  if(sum(di$value, na.rm = TRUE) < 0){
    w <- which.min(di$value)
  } else {
    w <- which.max(di$value)
  }
  data.frame(x = di$x[w], variable = v, value = di$value[w])
})
textdata <- do.call(rbind, textdata)

p <- ggplot(melt.data, aes(x = x, y = value, group = variable, color = variable)) +
  geom_vline(xintercept = log(cvfit$lambda.min), lty = 2, lwd = 1, colour = "red") +
  geom_vline(xintercept = log(cvfit$lambda.1se), lty = 2, lwd = 1, colour = "red") +
  geom_line(size = 1.2) +
  theme_bw() +
  xlab("Log lambda") +
  ylab("Coefficients") +
  theme(legend.position = "none") +
  geom_point(aes(x = -10, y = value), data = textdata, size = 2) +
  geom_text_repel(aes(x = x, y = value, label = variable), data = textdata) +
  scale_color_manual(values = rep(colors, length.out = length(unique(melt.data$variable))))

pdf(file = "lasso.pdf", width = 6, height = 5)
print(p)
dev.off()

coef_mat <- as.matrix(coef(fit, s = cvfit$lambda.min))

coef_mat <- coef_mat[rownames(coef_mat) != "(Intercept)", , drop = FALSE]

nonzero_coef <- coef_mat[coef_mat[, 1] != 0, , drop = FALSE]

result <- data.frame(
  Metabolite = rownames(nonzero_coef),
  Coefficient = round(nonzero_coef[, 1], 4)  
)

result <- result[order(abs(result$Coefficient), decreasing = TRUE), ]

print(result)

write.csv(result, "LASSO_coefficients.csv", row.names = FALSE)
