library(limma)
library(readxl)

inputFile="Tag_New_Matrix.xlsx"
sheetName="sheet1"
MetaboID="Metabo"


rt <- read_excel(inputFile, sheet = sheetName)
rt <- as.data.frame(rt, check.names = FALSE)


sample_cols <- grep("^(A|B)\\d+_(Control|Treat)$", colnames(rt), value = TRUE)
if(length(sample_cols) == 0){
  stop("没有匹配到样本列：请确认列名 A1_Control 或 B1_Treat，并且在 ", sheetName, " 中。")
}

feat <- as.character(rt[[1]])

exp <- rt[, sample_cols, drop = FALSE]
data <- matrix(as.numeric(as.matrix(exp)),
               nrow = nrow(exp),
               dimnames = list(feat, colnames(exp)))


rt <- avereps(data)


data <- normalizeBetweenArrays(rt)


Type <- sub("^.*_", "", colnames(data)) 


colnames(data) <- sub("_.*$", "", colnames(data))


outData <- rbind(id = paste0(colnames(data), "_", Type), data)
write.table(outData, file = paste0(MetaboID, ".normalize.txt"),
            sep = "\t", quote = FALSE, col.names = FALSE)
