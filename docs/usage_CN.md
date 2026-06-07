# run_Networkgenes_GO_KEGG_enrichment 中文详细注释版使用说明

## 这个脚本用途

该脚本用于对 `Networkgenes.txt` 中的人源候选基因进行 GO 和 KEGG 富集分析，并输出结果表和发表级图片。

## 运行前准备

### 1. 准备候选基因文件

文件名默认是：

```text
Networkgenes.txt
```

放在 `PROJECT_DIR` 指定的文件夹内。

推荐格式为一行一个基因名，无表头：

```text
CXCR2
AKR1C1
PGR
GPRC5A
```

### 2. 修改项目路径

打开 R 文件后，首先修改：

```r
PROJECT_DIR <- "F:/WorkBase/PAH Machine Learing"
```

把它改成你自己电脑上 `Networkgenes.txt` 所在的文件夹路径。

### 3. 安装 R 包

需要的主要 R 包包括：

```text
clusterProfiler
org.Hs.eg.db
AnnotationDbi
ggplot2
dplyr
stringr
readr
forcats
tidyr
```

其中 `clusterProfiler`、`org.Hs.eg.db`、`AnnotationDbi` 通常需要通过 Bioconductor 安装。

## 运行方法

在 RStudio 中打开：

```text
run_Networkgenes_GO_KEGG_enrichment_中文详细注释版.R
```

点击 `Source` 运行。

## 输出结果

脚本会自动创建结果文件夹：

```text
Networkgenes_GO_KEGG_results
```

主要输出包括：

- `Networkgenes_SYMBOL_to_ENTREZID_mapping.csv`
- `Networkgenes_unmapped_genes.csv`
- `GO_BP_enrichment_all_results.csv`
- `GO_CC_enrichment_all_results.csv`
- `GO_MF_enrichment_all_results.csv`
- `KEGG_enrichment_all_results.csv`
- `GO_KEGG_enrichment_all_results_combined.csv`
- `Networkgenes_GO_KEGG_summary.csv`
- GO/KEGG dotplot 和 barplot 的 PNG/PDF 图片

## 结果解释提醒

- `p.adjust` 是 BH 校正后的 P 值。
- `GeneRatio` 是输入基因中命中该条目的比例。
- `Count` 是命中该条目的输入基因数量。
- `Description` 是 GO term 或 KEGG pathway 名称。
- 富集分析只能说明基因集合与某些功能/通路存在统计聚集，不等同于机制因果证明。
