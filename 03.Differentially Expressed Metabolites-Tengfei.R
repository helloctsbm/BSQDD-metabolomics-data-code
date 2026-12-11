library(limma)
library(dplyr)
library(pheatmap)
library(ggplot2)

logFCfilter <- 0.263     
P.Value.Filter <- 0.05   
inputFile <- "Metabo.normalize.txt" 

# =========================
rt <- read.table(inputFile,
                 header = FALSE, sep = "\t", check.names = FALSE,
                 quote = "", comment.char = "", stringsAsFactors = FALSE)

colnames(rt) <- as.character(unlist(rt[1, ]))
rt <- rt[-1, , drop = FALSE]

rownames(rt) <- make.unique(as.character(rt[, 1]))
rt <- rt[, -1, drop = FALSE]

rt <- as.matrix(rt)
storage.mode(rt) <- "numeric"

data <- rt

Type <- sub("^.*_", "", colnames(data))   

if (!all(Type %in% c("Control", "Treat"))) {
  stop("分组信息只能是 Control 或 Treat。请检查输入文件第一行的样本名_分组。")
}

ord <- order(Type)
data <- data[, ord, drop = FALSE]
Type <- Type[ord]

Project <- rep("Metabo", length(Type))

# （A1/B1...）
colnames(data) <- sub("_.*$", "", colnames(data))

# =========================
keep <- rowMeans(is.na(data)) <= 0.2
data <- data[keep, , drop = FALSE]

# =========================
# 01
# =========================
design <- model.matrix(~0 + factor(Type, levels = c("Control", "Treat")))
colnames(design) <- c("Control", "Treat")
fit <- lmFit(data, design)
cont.matrix <- makeContrasts(Treat - Control, levels = design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2, robust = TRUE)   

allDiff <- topTable(fit2, adjust = "fdr", number = 200000)
allDiffOut <- rbind(id = colnames(allDiff), allDiff)
write.table(allDiffOut, file = "all.txt", sep = "\t", quote = FALSE, col.names = FALSE)

diffSig <- allDiff[with(allDiff, (abs(logFC) > logFCfilter & P.Value < P.Value.Filter)), ]
diffSigOut <- rbind(id = colnames(diffSig), diffSig)
write.table(diffSigOut, file = "diff.txt", sep = "\t", quote = FALSE, col.names = FALSE)

diffGeneExp <- data[row.names(diffSig), , drop = FALSE]
diffGeneExpOut <- rbind(id = paste0(colnames(diffGeneExp), "_", Type), diffGeneExp)
write.table(diffGeneExpOut, file = "diffGeneExp.txt", sep = "\t", quote = FALSE, col.names = FALSE)

# =========================
# 02
# =========================
geneNum <- 50
diffUp <- diffSig[diffSig$logFC > 0, , drop = FALSE]
diffDown <- diffSig[diffSig$logFC < 0, , drop = FALSE]

geneUp <- row.names(diffUp); geneDown <- row.names(diffDown)
if (nrow(diffUp) > geneNum) geneUp <- row.names(diffUp)[1:geneNum]
if (nrow(diffDown) > geneNum) geneDown <- row.names(diffDown)[1:geneNum]

hmGenes <- c(geneUp, geneDown)
hmGenes <- hmGenes[hmGenes %in% rownames(data)]
if (length(hmGenes) == 0) stop("没有可用于热图的差异代谢物（筛选阈值可能过严）。")

hmExp <- data[hmGenes, , drop = FALSE]

Type_display <- Type
Type_display[Type == "Control"] <- "Baseline"
Type_display[Type == "Treat"] <- "Week 16"
Type_display <- factor(Type_display, levels = c("Baseline", "Week 16"))
ann <- data.frame(Project = Project, Type = Type_display)
rownames(ann) <- colnames(data)

pdf(file = "heatmap.pdf", width = 10, height = 7)
pheatmap(hmExp,
         annotation_col = ann,
         color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(50),
         cluster_cols = FALSE,
         show_colnames = FALSE,
         scale = "row",
         fontsize = 8,
         fontsize_row = 5.5,
         fontsize_col = 8)
dev.off()

# =========================
# 03
# =========================
rt2 <- read.table("all.txt", header = TRUE, sep = "\t", check.names = FALSE)

Sig <- ifelse((rt2$P.Value < P.Value.Filter) & (abs(rt2$logFC) > logFCfilter),
              ifelse(rt2$logFC > logFCfilter, "Up", "Down"),
              "Not")
Sig[is.na(Sig)] <- "Not"
rt2 <- mutate(rt2, Sig = Sig)
rt2$Sig <- factor(rt2$Sig, levels = c("Down", "Not", "Up"))

p <- ggplot(rt2, aes(logFC, -log10(P.Value))) +
  geom_point(aes(col = Sig)) +
  scale_color_manual(values = c("#3498DB", "#95A5A6", "#E74C3C")) +
  labs(title = " ") + theme_bw() +
  theme(plot.title = element_text(size = 16, hjust = 0.5, face = "bold"))

pdf(file = "vol.pdf", width = 5.5, height = 4.5)
print(p)
dev.off()

# =========================
# 04
# =========================
sum(is.na(rt2$P.Value))
sum(is.na(rt2$logFC))
rt2[is.na(rt2$P.Value) | is.na(rt2$logFC), c("logFC", "P.Value")][1:5, ]