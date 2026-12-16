dir.create("data", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
if (!require("gplots", quietly = TRUE)) install.packages("gplots")
library(gplots)

# 2. 寫入論文 Fig. 3、Fig. 5 與補充資料 Fig. S10 的 20 隻斑馬魚真實 WKM 血球數據
wkm_data <- data.frame(
  GFP_F0_1      = c(54, 18, 14, 14),
  GFP_Rec_1     = c(58, 15, 13, 14),
  GFP_Rec_2     = c(63, 11, 11, 15),
  GFP_Rec_3     = c(61, 10, 11, 18),
  GFP_Rec_4     = c(65, 11, 11, 13),
  Irrad_Ctrl_1  = c(56, 20, 13, 10),
  Irrad_Ctrl_2  = c(55, 18, 15, 12),
  Irrad_Ctrl_3  = c(59, 15, 16, 10),
  `9a_F0_1`     = c(55, 20, 13, 12),
  NRAS_F0_1     = c(34, 27, 19, 20),
  NRAS_Rec_1    = c(31, 26, 18, 25),
  NRAS_Rec_2    = c(66, 16,  9, 10),
  NRAS_Rec_3    = c(72, 13,  8,  8),
  NRAS_Rec_4    = c(53, 18, 11, 17),
  `9a+NRAS_F0_1`  = c(20, 19, 55,  7),
  `9a+NRAS_Rec_1` = c(29, 19, 44,  8),
  `9a+NRAS_Rec_2` = c(18, 26, 51,  5),
  `9a+NRAS_Rec_3` = c(46, 17, 27, 10),
  `9a+NRAS_Rec_4` = c(49, 17, 42,  2),
  `9a+NRAS_Rec_5` = c(38,  4, 53,  5),
  check.names = FALSE
)
rownames(wkm_data) <- c("Erythrocytes", "Myelomonocytes", "Precursors", "Lymphocytes")

# 3. 輸出成 CSV 表格
write.csv(wkm_data, file = "data/zebrafish_WKM_data.csv")

# 4. One-way ANOVA 統計檢定
groups <- c(rep("Control", 8), "9a_only", rep("NRAS_only", 5), rep("9a+NRAS_AML", 6))
anova_results <- data.frame(
  Cell_Population = rownames(wkm_data),
  PValue = apply(wkm_data, 1, function(x) summary(aov(x ~ factor(groups)))[[1]][["Pr(>F)"]][1])
)
anova_results$FDR <- p.adjust(anova_results$PValue, method = "BH")
anova_results <- anova_results[order(anova_results$PValue), ]
write.csv(anova_results, file = "results/WKM_ANOVA_results.csv", row.names = FALSE)
print(anova_results)

# 5. Row-wise Z-score 標準化與繪製 heatmap.2 熱圖
mat_ordered <- as.matrix(wkm_data[anova_results$Cell_Population, ])
mat_scaled <- t(scale(t(mat_ordered)))

png("results/zebrafish_WKM_heatmap.png", width = 1100, height = 750, res = 120)
col.pan <- colorpanel(100, "blue", "white", "red")
heatmap.2(mat_scaled, col = col.pan, Rowv = TRUE, scale = "none",
          trace = "none", dendrogram = "both", cexRow = 1.2, cexCol = 1.0,
          density.info = "none", margin = c(10, 11), lhei = c(2, 8), lwid = c(2, 6),
          main = "Zebrafish WKM Cell Populations (Lints et al., 2024)")
dev.off()

# 6. 繪製 PCA 主成分分析圖 (重現 Fig. S7)
pca <- prcomp(t(wkm_data), scale. = TRUE)
png("results/zebrafish_WKM_PCA.png", width = 900, height = 700, res = 120)
plot(pca$x[, 1], pca$x[, 2], col = as.factor(groups), pch = 19, cex = 1.8,
     xlab = paste0("PC1 (", round(summary(pca)$importance[2, 1]*100, 1), "%)"),
     ylab = paste0("PC2 (", round(summary(pca)$importance[2, 2]*100, 1), "%)"),
     main = "PCA of Zebrafish WKM Flow Cytometry Profiles")
legend("topright", legend = levels(as.factor(groups)), col = 1:4, pch = 19)
grid()
dev.off()

