# Mutational Cooperativity of RUNX1::RUNX1T1 (9a) and NRAS(G12D) in Zebrafish AML

**Author:** Ting-Yu Wang | **Date:** 2026-12-16

## Quick Links for Review
- **Online Report (GitHub Pages):** https://tingyu-lab.github.io/zebrafish_AML/
- **Presentation Video (GitHub Release):** https://github.com/tingyu-lab/zebrafish_AML/releases/tag/video (`video.mp4`, 15.2 MB)
- **Repository:** https://github.com/tingyu-lab/zebrafish_AML

## 1. 研究背景與數據來源 (Background & Data Source)
本報告重現並分析 *Lints et al.* (2024), *Biology Open* (`10.1242/bio.060523`) 之斑馬魚急性骨髓性白血病（AML）模型實驗數據。該研究在斑馬魚造血幹／前驅細胞（HSPCs）中共表現人類致癌融合基因 `RUNX1::RUNX1T1` 剪接變異體 `9a` 與 `NRAS(G12D)` 突變，以探討兩者在白血病發生與全腎臟骨髓（WKM）血球組成重塑上的協同效應。

- **樣本分組（共 20 隻代表性個體，整理自 Fig. 3、Fig. 5 與補充資料 Fig. S10）**
  - `Control` (n = 8)：健康對照組（包含 GFP 轉殖魚與放射線照射對照組）
  - `9a_only` (n = 1)：單獨表現 `RUNX1::RUNX1T1 (9a)` 基因組
  - `NRAS_only` (n = 5)：單獨表現 `NRAS(G12D)` 基因組
  - `9a+NRAS_AML` (n = 6)：同時共表現 `9a` 與 `NRAS(G12D)` 之發病組
- **觀測指標（WKM 流式細胞儀四大血球族群百分比，%）**
  - `Erythrocytes`：紅血球
  - `Myelomonocytes`：骨髓單核球
  - `Precursors`：前驅／芽球細胞
  - `Lymphocytes`：淋巴球

## 2. 數據讀取與單因子變異數分析 (One-way ANOVA)
分析流程先讀取 `data/zebrafish_WKM_data.csv`（20 個樣本 × 4 個血球族群百分比矩陣），再依實驗分組建立 `groups` 向量，對每個血球族群執行單因子變異數分析（`aov(x ~ factor(groups))`），並以 Benjamini-Hochberg（BH）方法計算 `FDR` 多重檢定校正值；結果輸出至 `results/WKM_ANOVA_results.csv`。

- **表 2：各血球族群在不同基因型間之 One-way ANOVA 與 FDR 檢定結果**

| Cell_Population | PValue | FDR | Interpretation |
| :--- | ---: | ---: | :--- |
| Precursors | 0.000000 | 0.000001 | 族群比例在各基因型間具高度顯著差異 |
| Lymphocytes | 0.008616 | 0.013209 | 族群比例在各基因型間具顯著差異 |
| Erythrocytes | 0.009907 | 0.013209 | 族群比例在各基因型間具顯著差異 |
### R 程式碼 (分析腳本)

```r
library(gplots)

# 讀取整理好的 WKM 血球百分比數據
wkm_data <- read.csv("data/zebrafish_WKM_data.csv", row.names = 1, check.names = FALSE)

# 定義實驗分組並進行 One-way ANOVA 統計檢定
groups <- c(rep("Control", 8), "9a_only", rep("NRAS_only", 5), rep("9a+NRAS_AML", 6))

anova_results <- data.frame(
  Cell_Population = rownames(wkm_data),
  PValue = apply(wkm_data, 1, function(x) summary(aov(x ~ factor(groups)))[[1]][["Pr(>F)"]][1])
)
anova_results$FDR <- p.adjust(anova_results$PValue, method = "BH")
anova_results <- anova_results[order(anova_results$PValue), ]

print(anova_results)
```

- **核心 R 邏輯摘要（完整程式見 `analysis.R` 與 `report.Rmd`）**
## 3. 主要視覺化結果 (Key Figures)
以下圖表呈現各樣本與基因型在 WKM 四大血球族群上的分群結構與降維分布（完整互動式報告與表 1 明細請見 GitHub Pages）：

![Heatmap](results/zebrafish_WKM_heatmap.png)

![PCA](results/zebrafish_WKM_PCA.png)

## 4. 儲存庫結構與重現方式 (Repository Structure & Reproduction)
- `analysis.R`：資料前處理、One-way ANOVA、FDR 計算與繪圖主腳本
- `report.Rmd`：可重現 R Markdown 報告原始檔
- `report.html` / `index.html`：編譯後的網頁報告（供 GitHub Pages 展示）
- `data/`：整理後的 WKM 百分比資料（如 `zebrafish_WKM_data.csv`）
- `results/`：ANOVA 結果表（`WKM_ANOVA_results.csv`）與輸出圖檔（`zebrafish_WKM_heatmap.png`、`zebrafish_WKM_PCA.png`）

在 RStudio 開啟專案後執行 `analysis.R`，或以 `rmarkdown::render("report.Rmd")` 即可重新產生表格與圖檔。
